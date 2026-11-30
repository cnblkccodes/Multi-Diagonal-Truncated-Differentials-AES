#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <omp.h>
#include <math.h>
#include <inttypes.h>

#ifndef NUM_KEYS
#define NUM_KEYS 100
#endif
#ifndef NUM_THREADS
#define NUM_THREADS 12
#endif
#ifndef RNG_SEED
#define RNG_SEED ((uint32_t)time(NULL))
#endif

#define STATE_NIBBLES        16
#define BLOCK_NIBBLES        16
#define KEY_BYTES            8
#define ROUNDS               5

#ifndef STRUCTURES_LOG2
#define STRUCTURES_LOG2 29
#endif
#define NUM_STRUCTURES (UINT64_C(1) << STRUCTURES_LOG2)
#define PAIRS_PER_STRUCTURE UINT64_C(120)
#define TEXTS_PER_STRUCTURE  16




static uint32_t rng_state[4];

static inline uint32_t rotl(const uint32_t x, int k)
{
    return (x << k) | (x >> (32 - k));
}

static uint32_t next_prng(void)
{
    const uint32_t result =
        rotl(rng_state[0] + rng_state[3], 7) + rng_state[0];

    const uint32_t t = rng_state[1] << 9;

    rng_state[2] ^= rng_state[0];
    rng_state[3] ^= rng_state[1];
    rng_state[1] ^= rng_state[2];
    rng_state[0] ^= rng_state[3];

    rng_state[2] ^= t;
    rng_state[3] = rotl(rng_state[3], 11);

    return result;
}

static void init_prng(uint32_t seed)
{
    rng_state[0] = seed ^ 0x12345678;
    rng_state[1] = seed ^ 0x87654321;
    rng_state[2] = seed ^ 0xDEADBEEF;
    rng_state[3] = seed ^ 0xCAFEBABE;

    for (int i = 0; i < 20; ++i)
        next_prng();
}










static const uint8_t SMALL_AES_SBOX[16] = {
    0x6, 0xB, 0x5, 0x4,
    0x2, 0xE, 0x7, 0xA,
    0x9, 0xD, 0xF, 0xC,
    0x3, 0x1, 0x0, 0x8
};





static uint8_t gf16_mul(uint8_t a, uint8_t b)
{
    uint8_t result = 0;
    a &= 0xF;
    b &= 0xF;

    for (int i = 0; i < 4; ++i)
    {
        if (b & 1)
            result ^= a;

        b >>= 1;
        uint8_t carry = a & 0x8;
        a <<= 1;

        if (carry)
            a ^= 0x13;

        a &= 0xF;
    }

    return result & 0xF;
}

static void sub_bytes(uint8_t state[STATE_NIBBLES])
{
    for (int i = 0; i < STATE_NIBBLES; ++i)
        state[i] = SMALL_AES_SBOX[state[i] & 0xF];
}

static void shift_rows(uint8_t state[STATE_NIBBLES])
{
    uint8_t tmp[STATE_NIBBLES];

    tmp[0]  = state[0];
    tmp[1]  = state[5];
    tmp[2]  = state[10];
    tmp[3]  = state[15];

    tmp[4]  = state[4];
    tmp[5]  = state[9];
    tmp[6]  = state[14];
    tmp[7]  = state[3];

    tmp[8]  = state[8];
    tmp[9]  = state[13];
    tmp[10] = state[2];
    tmp[11] = state[7];

    tmp[12] = state[12];
    tmp[13] = state[1];
    tmp[14] = state[6];
    tmp[15] = state[11];

    memcpy(state, tmp, STATE_NIBBLES);
}

static void mix_columns(uint8_t state[STATE_NIBBLES])
{
    uint8_t tmp[STATE_NIBBLES];

    for (int col = 0; col < 4; ++col)
    {
        int base = 4 * col;

        uint8_t c0 = state[base + 0] & 0xF;
        uint8_t c1 = state[base + 1] & 0xF;
        uint8_t c2 = state[base + 2] & 0xF;
        uint8_t c3 = state[base + 3] & 0xF;

        tmp[base + 0] =
            gf16_mul(0x2, c0) ^ gf16_mul(0x3, c1) ^ c2 ^ c3;

        tmp[base + 1] =
            c0 ^ gf16_mul(0x2, c1) ^ gf16_mul(0x3, c2) ^ c3;

        tmp[base + 2] =
            c0 ^ c1 ^ gf16_mul(0x2, c2) ^ gf16_mul(0x3, c3);

        tmp[base + 3] =
            gf16_mul(0x3, c0) ^ c1 ^ c2 ^ gf16_mul(0x2, c3);

        tmp[base + 0] &= 0xF;
        tmp[base + 1] &= 0xF;
        tmp[base + 2] &= 0xF;
        tmp[base + 3] &= 0xF;
    }

    memcpy(state, tmp, STATE_NIBBLES);
}

static void add_round_key(
    uint8_t state[STATE_NIBBLES],
    const uint8_t RK[STATE_NIBBLES])
{
    for (int i = 0; i < STATE_NIBBLES; ++i)
        state[i] ^= RK[i] & 0xF;
}





static void small_aes_key_schedule(
    const uint8_t key[KEY_BYTES],
    uint8_t round_keys[ROUNDS + 1][STATE_NIBBLES])
{
    for (int i = 0; i < KEY_BYTES; ++i)
    {
        round_keys[0][2 * i] = (key[i] >> 4) & 0xF;
        round_keys[0][2 * i + 1] = key[i] & 0xF;
    }

    uint8_t kappa = 0x1;

    for (int r = 1; r <= ROUNDS; ++r)
    {
        const uint8_t *prev = round_keys[r - 1];
        uint8_t *curr = round_keys[r];
        uint8_t temp[4];

        temp[0] = SMALL_AES_SBOX[prev[13]];
        temp[1] = SMALL_AES_SBOX[prev[14]];
        temp[2] = SMALL_AES_SBOX[prev[15]];
        temp[3] = SMALL_AES_SBOX[prev[12]];

        temp[0] ^= kappa;

        for (int j = 0; j < 4; ++j)
            curr[j] = (prev[j] ^ temp[j]) & 0xF;

        for (int q = 1; q < 4; ++q)
        {
            for (int j = 0; j < 4; ++j)
            {
                curr[4 * q + j] =
                    (prev[4 * q + j] ^ curr[4 * (q - 1) + j]) & 0xF;
            }
        }

        kappa = gf16_mul(0x2, kappa);
    }
}





static void small_aes_round(
    uint8_t state[STATE_NIBBLES],
    const uint8_t RK[STATE_NIBBLES])
{
    sub_bytes(state);
    shift_rows(state);
    mix_columns(state);
    add_round_key(state, RK);
}

static void small_aes_final_round(
    uint8_t state[STATE_NIBBLES],
    const uint8_t RK[STATE_NIBBLES])
{
    sub_bytes(state);
    shift_rows(state);
    add_round_key(state, RK);
}

static void small_aes_encrypt(
    uint8_t state[STATE_NIBBLES],
    const uint8_t round_keys[ROUNDS + 1][STATE_NIBBLES])
{
    add_round_key(state, round_keys[0]);

    for (int r = 1; r < ROUNDS; ++r)
        small_aes_round(state, round_keys[r]);

    small_aes_final_round(state, round_keys[ROUNDS]);
}


static const unsigned diag[4][4]={{0,5,10,15},{1,6,11,12},{2,7,8,13},{3,4,9,14}};

static uint8_t invs[16];
static uint16_t imc[65536];
static void init_inverse(void){
    for(unsigned i=0;i<16;i++) invs[SMALL_AES_SBOX[i]]=i;
    for(unsigned x=0;x<65536;x++){
        uint8_t s[16]={0}; for(int j=0;j<4;j++) s[j]=(x>>(4*j))&15;
        mix_columns(s); unsigned y=0; for(int j=0;j<4;j++) y|=(unsigned)s[j]<<(4*j);
        imc[y]=x;
    }
}
static void decrypt(uint8_t s[16],const uint8_t rk[ROUNDS+1][16]){
    for(int r=ROUNDS;r>=1;r--){
        add_round_key(s,rk[r]);
        if(r!=ROUNDS) for(int c=0;c<4;c++){
            unsigned x=0; for(int j=0;j<4;j++) x|=(unsigned)s[4*c+j]<<(4*j);
            x=imc[x]; for(int j=0;j<4;j++) s[4*c+j]=(x>>(4*j))&15;
        }
        uint8_t t[16]; for(int c=0;c<4;c++) for(int j=0;j<4;j++) t[4*((c+j)%4)+j]=invs[s[4*c+j]];
        memcpy(s,t,16);
    }
    add_round_key(s,rk[0]);
}



static void reverse5(uint8_t s[16],const uint8_t rk[ROUNDS+1][16]){
    add_round_key(s,rk[5]); decrypt(s,rk);
}
static uint64_t mix(uint64_t z){z=(z^(z>>30))*UINT64_C(0xbf58476d1ce4e5b9);z=(z^(z>>27))*UINT64_C(0x94d049bb133111eb);return z^(z>>31);}
static void structure(uint16_t p[16][4],const uint8_t rk[ROUNDS+1][16],uint64_t seed,uint64_t id,unsigned pos){
    uint64_t fixed=mix(seed+id); uint8_t base[16];
    for(unsigned i=0;i<16;i++)base[i]=(fixed>>(4*i))&15;
    for(unsigned x=0;x<16;x++){
        uint8_t s[16];memcpy(s,base,16);s[pos]=x;reverse5(s,rk);
        for(unsigned d=0;d<4;d++){unsigned v=0;for(unsigned j=0;j<4;j++)v|=(unsigned)s[diag[d][j]]<<(4*j);p[x][d]=v;}
    }
}
static uint64_t grouped(const uint16_t p[16][4]){
    uint64_t hits=0;
    for(unsigned d=0;d<4;d++){
        int head[32]={0},next[16];
        for(unsigned i=0;i<16;i++){
            unsigned h=((uint32_t)p[i][d]*UINT32_C(0x9e3779b1))>>27;
            for(int j=head[h];j;j=next[j-1]){
                unsigned q=j-1;if(p[i][d]!=p[q][d])continue;
                unsigned z=0;for(unsigned a=0;a<4;a++)z+=p[i][a]==p[q][a];hits+=z==1;
            }
            next[i]=head[h];head[h]=i+1;
        }
    }return hits;
}
static uint64_t brute(const uint16_t p[16][4]){
    uint64_t h=0;for(unsigned i=0;i<16;i++)for(unsigned j=0;j<i;j++){
        unsigned z=0;for(unsigned d=0;d<4;d++)z+=p[i][d]==p[j][d];h+=z==1;
    }return h;
}
static void tests(void){
    uint8_t key[8]={0},rk[ROUNDS+1][16];small_aes_key_schedule(key,rk);
    for(int i=0;i<1000;i++){
        uint8_t s[16],t[16];for(int j=0;j<16;j++)s[j]=next_prng()&15;
        memcpy(t,s,16);small_aes_encrypt(t,rk);add_round_key(t,rk[5]);reverse5(t,rk);
        if(memcmp(s,t,16))abort();
    }puts("5-round pre-MC checkpoint round-trip PASS");
    uint16_t p[16][4];for(unsigned i=0;i<4096;i++){structure(p,rk,123,i,i%4);if(grouped(p)!=brute(p))abort();}
    for(unsigned i=0;i<16;i++)for(unsigned d=0;d<4;d++)p[i][d]=i;
    p[1][0]=0;p[2][0]=0;p[2][1]=0;if(grouped(p)!=2||brute(p)!=2)abort();
    puts("Grouping vs brute-force PASS");
}
static void report(FILE*f,const char*label,uint64_t s,uint64_t h,double elapsed){
    uint64_t n=s*120;double p=(double)h/n;
    fprintf(f,"\n%s\nTotal structures: %"PRIu64"\nTotal ciphertexts: %"PRIu64"\nTotal valid pairs: %"PRIu64"\nE5 count: %"PRIu64"\nP(E5): %.17g\nlog2(P(E5)): %.15f\nExecution time: %.3f s\n",label,s,s*16,n,h,p,log2(p),elapsed);fflush(f);
}
_Static_assert(STRUCTURES_LOG2>=0 && STRUCTURES_LOG2<=48,"Invalid structures");
_Static_assert(NUM_KEYS>0 && NUM_THREADS>0,"Invalid parameters");
int main(int argc,char**argv){
    omp_set_dynamic(0);omp_set_num_threads(NUM_THREADS);init_prng(1234567);init_inverse();tests();
    if(argc>1&&!strcmp(argv[1],"--test"))return 0;
    uint32_t seed=RNG_SEED;init_prng(seed);uint64_t S=NUM_STRUCTURES,done=0,total=0;
    if(S>UINT64_MAX/480/NUM_KEYS){fprintf(stderr,"Pair count overflow\n");return 1;}
    FILE*f=fopen("small_aes_e5_results.txt","a");if(!f){perror("results");return 1;}
    FILE*outs[2]={stdout,f};double start=omp_get_wtime();
    for(int o=0;o<2;o++){fprintf(outs[o],"\nNEW EXPERIMENT\nSeed=%"PRIu32" keys=%d structures/position/key=%"PRIu64" threads=%d\n",seed,NUM_KEYS,S,NUM_THREADS);fflush(outs[o]);}
    for(int i=0;i<NUM_KEYS;i++){
        uint8_t key[8],rk[ROUNDS+1][16];for(int j=0;j<8;j++)key[j]=(uint8_t)next_prng();small_aes_key_schedule(key,rk);
        uint64_t ss=(uint64_t)next_prng()<<32;ss|=next_prng();uint64_t hits=0;double t=omp_get_wtime();
        for(int o=0;o<2;o++){fprintf(outs[o],"KEY %d/%d | master key=",i+1,NUM_KEYS);for(int j=0;j<8;j++)fprintf(outs[o],"%02x",key[j]);fprintf(outs[o]," | structure seed=%"PRIu64"\n",ss);fflush(outs[o]);}
        #pragma omp parallel for schedule(static) reduction(+:hits)
        for(uint64_t j=0;j<4*S;j++){uint16_t p[16][4];structure(p,rk,ss,j,j%4);hits+=grouped(p);}
        total+=hits;done+=4*S;double elapsed=omp_get_wtime()-t;
        for(int o=0;o<2;o++){report(outs[o],"KEY FINISHED",4*S,hits,elapsed);report(outs[o],"CUMULATIVE RESULTS",done,total,omp_get_wtime()-start);}
    }
    for(int o=0;o<2;o++)report(outs[o],"ALL KEYS FINISHED",done,total,omp_get_wtime()-start);fclose(f);return 0;
}
