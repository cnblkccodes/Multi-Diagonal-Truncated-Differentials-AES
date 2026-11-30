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
#define ROUNDS               6

#ifndef STRUCTURES_LOG2
#define STRUCTURES_LOG2 16
#endif
#define NUM_STRUCTURES (UINT64_C(1) << STRUCTURES_LOG2)
#define PAIRS_PER_STRUCTURE UINT64_C(1658880000)
#define TEXTS_PER_STRUCTURE  65536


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
static const unsigned invdiag[4]={0,7,10,13};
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
typedef struct {uint16_t p[4];} Record;
static int valid(unsigned a,unsigned b){unsigned x=a^b;return (x&15)&&(x&240)&&(x&3840)&&(x&61440);}
static void generate(Record *a,unsigned n,uint64_t fixed,const uint8_t rk[ROUNDS+1][16]){
    uint8_t base[16]={0};for(int i=0;i<16;i++) if(i!=0&&i!=7&&i!=10&&i!=13){base[i]=fixed&15;fixed>>=4;}
    for(unsigned x=0;x<n;x++){
        uint8_t s[16];memcpy(s,base,16);for(int j=0;j<4;j++)s[invdiag[j]]=(x>>(4*j))&15;
        decrypt(s,rk);for(int d=0;d<4;d++){unsigned v=0;for(int j=0;j<4;j++)v|=(unsigned)s[diag[d][j]]<<(4*j);a[x].p[d]=v;}
    }
}
static uint64_t grouped(const Record*a,unsigned n,int *head,int *next){
    uint64_t hits=0;
    for(int d=0;d<4;d++){
        for(unsigned i=0;i<65536;i++)head[i]=-1;
        for(unsigned i=0;i<n;i++){
            unsigned v=a[i].p[d];for(int j=head[v];j>=0;j=next[j]){
                if(!valid(i,(unsigned)j))continue;
                int z=0;for(int q=0;q<4;q++)z+=a[i].p[q]==a[j].p[q];hits+=z==1;
            }
            next[i]=head[v];head[v]=i;
        }
    }return hits;
}
static void tests(void){
    uint8_t key[8]={0},rk[ROUNDS+1][16];small_aes_key_schedule(key,rk);
    for(int i=0;i<1000;i++){uint8_t s[16],t[16];for(int j=0;j<16;j++)s[j]=next_prng()&15;memcpy(t,s,16);small_aes_encrypt(t,rk);decrypt(t,rk);if(memcmp(s,t,16))abort();}
    puts("6-round round-trip PASS");
    Record *a=malloc(65536*sizeof *a);int *h=malloc(65536*sizeof *h),*l=malloc(65536*sizeof *l);if(!a||!h||!l)abort();
    generate(a,65536,1234567,rk);uint64_t b=0;
    for(unsigned i=0;i<65536;i++)if(valid(0,i))b++;
    if(b!=50625)abort();
    uint64_t g=grouped(a,65536,h,l), ref=0;
    for(unsigned i=0;i<65536;i++)for(unsigned j=0;j<i;j++){
        if(!valid(i,j))continue;
        unsigned z=0;for(int d=0;d<4;d++)z+=a[i].p[d]==a[j].p[d];ref+=z==1;
    }
    if(g!=ref)abort();
    printf("Structure denominator PASS; sample E6 count=%"PRIu64"\n",g);
    free(a);free(h);free(l);
}
static void report(FILE*f,const char*label,uint64_t n,uint64_t e,uint64_t structures,double elapsed){
    double p=(double)e/n;fprintf(f,"\n%s\nTotal structures: %"PRIu64"\nTotal ciphertexts: %"PRIu64"\nTotal valid pairs: %"PRIu64"\nE6 count: %"PRIu64"\nP(E6): %.17g\nlog2(P(E6)): %.15f\nExecution time: %.3f s\n",label,structures,structures*65536,n,e,p,log2(p),elapsed);fflush(f);
}
int main(int argc,char**argv){
    if(NUM_KEYS<1||NUM_THREADS<1||STRUCTURES_LOG2<0||STRUCTURES_LOG2>32||NUM_STRUCTURES>UINT64_MAX/PAIRS_PER_STRUCTURE/NUM_KEYS)return 1;
    init_prng(1234567);init_inverse();tests();if(argc>1&&!strcmp(argv[1],"--test"))return 0;
    uint32_t seed=RNG_SEED;init_prng(seed);omp_set_dynamic(0);omp_set_num_threads(NUM_THREADS);
    FILE*f=fopen("small_aes_e6_results.txt","a");if(!f){perror("results");return 1;}
    printf("Seed=%"PRIu32" keys=%d structures/key=%"PRIu64" threads=%d\n",seed,NUM_KEYS,NUM_STRUCTURES,NUM_THREADS);
    fprintf(f,"\nNEW EXPERIMENT Seed=%"PRIu32" keys=%d structures/key=%"PRIu64" threads=%d\n",seed,NUM_KEYS,NUM_STRUCTURES,NUM_THREADS);fflush(f);
    uint64_t total=0;double start=omp_get_wtime();
    for(int k=0;k<NUM_KEYS;k++){
        uint8_t key[8],rk[ROUNDS+1][16];for(int j=0;j<8;j++)key[j]=next_prng()&255;small_aes_key_schedule(key,rk);
        uint64_t mul=((uint64_t)next_prng()<<32)|next_prng()|1,off=((uint64_t)next_prng()<<32)|next_prng();
        printf("KEY %d/%d | master key=",k+1,NUM_KEYS);fprintf(f,"KEY %d/%d | master key=",k+1,NUM_KEYS);for(int j=0;j<8;j++){printf("%02x",key[j]);fprintf(f,"%02x",key[j]);}puts("");fputc('\n',f);fflush(f);
        uint64_t hits=0;double t=omp_get_wtime();
        #pragma omp parallel reduction(+:hits)
        {
            Record*a=malloc(65536*sizeof *a);int*h=malloc(65536*sizeof *h),*l=malloc(65536*sizeof *l);if(!a||!h||!l)abort();
            #pragma omp for schedule(static)
            for(uint64_t j=0;j<NUM_STRUCTURES;j++){uint64_t fixed=(j*mul+off)&((UINT64_C(1)<<48)-1);generate(a,65536,fixed,rk);hits+=grouped(a,65536,h,l);}
            free(a);free(h);free(l);
        }
        total+=hits;uint64_t n=NUM_STRUCTURES*PAIRS_PER_STRUCTURE;report(stdout,"KEY FINISHED",n,hits,NUM_STRUCTURES,omp_get_wtime()-t);report(f,"KEY FINISHED",n,hits,NUM_STRUCTURES,omp_get_wtime()-t);
        report(stdout,"CUMULATIVE RESULTS",n*(k+1),total,NUM_STRUCTURES*(k+1),omp_get_wtime()-start);report(f,"CUMULATIVE RESULTS",n*(k+1),total,NUM_STRUCTURES*(k+1),omp_get_wtime()-start);
    }fclose(f);return 0;
}
