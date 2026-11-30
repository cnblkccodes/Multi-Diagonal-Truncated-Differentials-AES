#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <omp.h>
#include <math.h>
#include <inttypes.h>
#include <stdarg.h>

static FILE *result_log=NULL;
static void dual_printf(const char *fmt, ...) {
    va_list ap, cp; va_start(ap,fmt); va_copy(cp,ap);
    vprintf(fmt,ap);
    if(result_log) { vfprintf(result_log,fmt,cp); fflush(result_log); }
    va_end(cp); va_end(ap);
}
#define printf(...) dual_printf(__VA_ARGS__)
static void open_result_log(void) {
    char filename[128]; time_t now=time(NULL); struct tm *tmv=localtime(&now);
    if(tmv) strftime(filename,sizeof filename,"m1_sonuclar_%Y%m%d_%H%M%S.txt",tmv);
    else snprintf(filename,sizeof filename,"m1_sonuclar.txt");
    result_log=fopen(filename,"w");
    if(!result_log) fprintf(stderr,"WARNING: Result file could not be opened\n");
    else printf("Result log: %s\n",filename);
}


#ifndef NUM_KEYS
#define NUM_KEYS 125000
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
#define STRUCTURES_LOG2 23
#endif
#define NUM_STRUCTURES (UINT64_C(1) << STRUCTURES_LOG2)


/* ============================================================
   XOSHIRO128++ PRNG
   ============================================================ */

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


/* ============================================================
   Small-AES — CMR05

   State:

       0   4   8  12
       1   5   9  13
       2   6  10  14
       3   7  11  15
   ============================================================ */

static const uint8_t SMALL_AES_SBOX[16] = {
    0x6, 0xB, 0x5, 0x4,
    0x2, 0xE, 0x7, 0xA,
    0x9, 0xD, 0xF, 0xC,
    0x3, 0x1, 0x0, 0x8
};


/* ============================================================
   GF(2^4)
   polynomial = x^4 + x + 1
   ============================================================ */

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


/* ============================================================
   SubBytes
   ============================================================ */

static void sub_bytes(uint8_t state[STATE_NIBBLES])
{
    for (int i = 0; i < STATE_NIBBLES; ++i)
        state[i] = SMALL_AES_SBOX[state[i] & 0xF];
}


/* ============================================================
   ShiftRows
   ============================================================ */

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


/* ============================================================
   MixColumns
   ============================================================ */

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
            gf16_mul(0x2, c0) ^
            gf16_mul(0x3, c1) ^
            c2 ^
            c3;

        tmp[base + 1] =
            c0 ^
            gf16_mul(0x2, c1) ^
            gf16_mul(0x3, c2) ^
            c3;

        tmp[base + 2] =
            c0 ^
            c1 ^
            gf16_mul(0x2, c2) ^
            gf16_mul(0x3, c3);

        tmp[base + 3] =
            gf16_mul(0x3, c0) ^
            c1 ^
            c2 ^
            gf16_mul(0x2, c3);

        tmp[base + 0] &= 0xF;
        tmp[base + 1] &= 0xF;
        tmp[base + 2] &= 0xF;
        tmp[base + 3] &= 0xF;
    }

    memcpy(state, tmp, STATE_NIBBLES);
}


/* ============================================================
   AddRoundKey
   ============================================================ */

static void add_round_key(
    uint8_t state[STATE_NIBBLES],
    const uint8_t RK[STATE_NIBBLES])
{
    for (int i = 0; i < STATE_NIBBLES; ++i)
        state[i] ^= RK[i] & 0xF;
}


/* ============================================================
   Key schedule

   Verified against the reference Small-AES test vector:

   Key = 01 23 45 67 89 ab cd ef

   RK0 =
   0 1 2 3  4 5 6 7  8 9 a b  c d e f

   RK1 =
   0 1 a 0  4 4 c 7  c d 6 c  0 0 8 3

   RK2 =
   4 8 e 6  0 c 2 1  c 1 4 d  c 1 c e
   ============================================================ */

static void small_aes_key_schedule(
    const uint8_t key[KEY_BYTES],
    uint8_t round_keys[ROUNDS + 1][STATE_NIBBLES])
{
    /*
     * Unpack the 64-bit master key into 16 nibbles.
     */
    for (int i = 0; i < KEY_BYTES; ++i)
    {
        round_keys[0][2 * i] =
            (key[i] >> 4) & 0xF;

        round_keys[0][2 * i + 1] =
            key[i] & 0xF;
    }

    uint8_t kappa = 0x1;

    for (int r = 1; r <= ROUNDS; ++r)
    {
        const uint8_t *prev = round_keys[r - 1];
        uint8_t *curr = round_keys[r];

        /*
         * RotWord of the last column:
         *
         * (12,13,14,15) -> (13,14,15,12)
         *
         * followed by the Small-AES S-box.
         */
        uint8_t temp[4];

        temp[0] = SMALL_AES_SBOX[prev[13]];
        temp[1] = SMALL_AES_SBOX[prev[14]];
        temp[2] = SMALL_AES_SBOX[prev[15]];
        temp[3] = SMALL_AES_SBOX[prev[12]];

        /*
         * Round constant is applied to the first nibble.
         */
        temp[0] ^= kappa;

        /*
         * First column.
         */
        for (int j = 0; j < 4; ++j)
            curr[j] = (prev[j] ^ temp[j]) & 0xF;

        /*
         * Remaining columns:
         *
         * W_i = W_{i-4} XOR W_{i-1}
         */
        for (int q = 1; q < 4; ++q)
        {
            for (int j = 0; j < 4; ++j)
            {
                curr[4 * q + j] =
                    (prev[4 * q + j] ^
                     curr[4 * (q - 1) + j]) & 0xF;
            }
        }

        /*
         * Next round constant in GF(2^4).
         */
        kappa = gf16_mul(0x2, kappa);
    }
}


/* ============================================================
   Rounds
   ============================================================ */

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


/* ============================================================
   EXPERIMENT

   Plaintext structure:
     - only nibble 0 is active;
     - nibble 0 takes all 16 values 0,...,15;
     - the other 15 nibbles are fixed randomly per structure.

   Each structure: C(16,2) = 120 unordered pairs.
   Structures per key: 2^19.
   Total tested pairs per key: 120 * 2^19.

   Inverse diagonals:

     D0 = {0,7,10,13}
     D1 = {1,4,11,14}
     D2 = {2,5,8,15}
     D3 = {3,6,9,12}

   17 conditions are counted simultaneously.

   1a)
     D0 passive, others free
     D1 passive, others free
     D2 passive, others free
     D3 passive, others free

   1b)
     D0,D1 passive, others free
     D0,D2 passive, others free
     D0,D3 passive, others free
     D1,D2 passive, others free
     D1,D3 passive, others free
     D2,D3 passive, others free

   2a)
     Exactly 1 passive and 3 active inverse diagonals.

   2b)
     Exactly 2 passive and 2 active inverse diagonals.

   3a)
     At least 1 passive inverse diagonal.

   3b)
     At least 2 passive inverse diagonals.

   A diagonal is passive iff all four nibble differences are 0.

   The same plaintexts, ciphertexts and ciphertext pairs are used
   for all 17 conditions.
   ============================================================ */

#define TEXTS_PER_STRUCTURE  16
#define NUM_COUNTERS         18


/* ============================================================
   Generate plaintext structure
   ============================================================ */

/* Bijective integer mixing modulo 2^60: no repeated structures
   within a key. Odd multiplier and offset chosen per key. */
static void generate_fixed_part(uint8_t fixed[BLOCK_NIBBLES],
                                uint64_t index, uint64_t mul, uint64_t offset)
{
    const uint64_t mask = (UINT64_C(1)<<60)-1;
    uint64_t x = (index + offset) & mask;
    x ^= x >> 27; x = (x * mul) & mask;
    x ^= x >> 23; x = (x * UINT64_C(0x9e3779b97f4a7c15)) & mask;
    x ^= x >> 29;
    fixed[0] = 0;
    for (int i=1;i<16;++i) { fixed[i]=(uint8_t)(x & 15); x >>= 4; }
}

static void generate_plaintext(
    uint8_t plaintext[BLOCK_NIBBLES],
    const uint8_t fixed[BLOCK_NIBBLES],
    uint8_t active_value)
{
    memcpy(plaintext, fixed, BLOCK_NIBBLES);

    plaintext[0] = active_value & 0xF;
}


/* ============================================================
   Test the four inverse diagonals simultaneously.

   Returned mask:

     bit 0 = 1 iff D0 = {0,7,10,13} is passive
     bit 1 = 1 iff D1 = {1,4,11,14} is passive
     bit 2 = 1 iff D2 = {2,5,8,15} is passive
     bit 3 = 1 iff D3 = {3,6,9,12} is passive
   ============================================================ */

static inline uint8_t get_passive_inverse_diagonal_mask(
    const uint8_t c1[BLOCK_NIBBLES],
    const uint8_t c2[BLOCK_NIBBLES])
{
    uint8_t mask = 0;

    /*
     * D0 = {0,7,10,13}
     */
    if (((c1[0]  ^ c2[0])  == 0) &&
        ((c1[7]  ^ c2[7])  == 0) &&
        ((c1[10] ^ c2[10]) == 0) &&
        ((c1[13] ^ c2[13]) == 0))
    {
        mask |= 0x1;
    }

    /*
     * D1 = {1,4,11,14}
     */
    if (((c1[1]  ^ c2[1])  == 0) &&
        ((c1[4]  ^ c2[4])  == 0) &&
        ((c1[11] ^ c2[11]) == 0) &&
        ((c1[14] ^ c2[14]) == 0))
    {
        mask |= 0x2;
    }

    /*
     * D2 = {2,5,8,15}
     */
    if (((c1[2]  ^ c2[2])  == 0) &&
        ((c1[5]  ^ c2[5])  == 0) &&
        ((c1[8]  ^ c2[8])  == 0) &&
        ((c1[15] ^ c2[15]) == 0))
    {
        mask |= 0x4;
    }

    /*
     * D3 = {3,6,9,12}
     */
    if (((c1[3]  ^ c2[3])  == 0) &&
        ((c1[6]  ^ c2[6])  == 0) &&
        ((c1[9]  ^ c2[9])  == 0) &&
        ((c1[12] ^ c2[12]) == 0))
    {
        mask |= 0x8;
    }

    return mask;
}


/* Packed-state accelerated Small-AES. Each nibble occupies 4 bits of uint64_t.
   T[i][x] is the full linear contribution of SBOX[x] at input position i
   through ShiftRows and MixColumns. The final round can be omitted ONLY for
   inverse-diagonal zero-difference classification: bijective S-boxes and
   the last XOR key preserve equality; ShiftRows maps each pre-final column
   exactly to one output inverse diagonal. */
static uint64_t ROUND_T[16][16];
/* Quad-fused tables: 4 x 65536 x 8 bytes = 2 MiB. */
static uint64_t ROUND_QUAD[4][65536];
static inline uint64_t pack_state(const uint8_t a[16]) {
    uint64_t x=0;
    for (int i=0;i<16;++i) x|=(uint64_t)(a[i]&15)<<(4*i);
    return x;
}
static inline void unpack_state(uint64_t x,uint8_t a[16]) {
    for(int i=0;i<16;++i) a[i]=(uint8_t)((x>>(4*i))&15);
}
static void init_round_tables(void) {
    for(int i=0;i<16;++i) for(int x=0;x<16;++x) {
        uint8_t a[16]={0};
        a[i]=SMALL_AES_SBOX[x];
        shift_rows(a);
        mix_columns(a);
        ROUND_T[i][x]=pack_state(a);
    }
}
static void init_quad_tables(void) {
    for(int q=0;q<4;++q)
        for(unsigned x=0;x<65536;++x)
            ROUND_QUAD[q][x] = ROUND_T[4*q][x&15]
                ^ ROUND_T[4*q+1][(x>>4)&15]
                ^ ROUND_T[4*q+2][(x>>8)&15]
                ^ ROUND_T[4*q+3][(x>>12)&15];
}
static inline uint64_t fast_round(uint64_t s,uint64_t key) {
    return key ^ ROUND_QUAD[0][s&65535]
               ^ ROUND_QUAD[1][(s>>16)&65535]
               ^ ROUND_QUAD[2][(s>>32)&65535]
               ^ ROUND_QUAD[3][s>>48];
}
static inline uint64_t fast_pre_final(uint64_t s,const uint64_t rk[ROUNDS+1]) {
    s ^= rk[0];
    for(int r=1;r<ROUNDS;++r) s=fast_round(s,rk[r]);
    return s;
}
/* Packed state pre-final columns are equivalent to output inverse diagonals.
   For grouped(), present these four columns as the usual inverse diagonals. */
static inline void pre_final_to_virtual_ciphertext(uint64_t s,uint8_t ct[16]) {
    static const uint8_t pos[4][4]={{0,7,10,13},{1,4,11,14},{2,5,8,15},{3,6,9,12}};
    for(int d=0;d<4;++d)
        for(int j=0;j<4;++j)
            ct[pos[d][j]]=(uint8_t)((s>>(4*(4*d+j)))&15);
}
static int validate_fast_cipher(void) {
    uint8_t key[8],rk[ROUNDS+1][16],plain[16],a[16],b[16];
    uint64_t prk[ROUNDS+1];
    for(int k=0;k<8;++k) {
        for(int i=0;i<8;++i) key[i]=(uint8_t)((k*31+i*73+11)&255);
        small_aes_key_schedule(key,rk);
        for(int r=0;r<=ROUNDS;++r) prk[r]=pack_state(rk[r]);
        for(int v=0;v<256;++v) {
            for(int i=0;i<16;++i) plain[i]=(uint8_t)((v*13+i*7+k*3)&15);
            memcpy(a,plain,16); small_aes_encrypt(a,rk);
            pre_final_to_virtual_ciphertext(fast_pre_final(pack_state(plain),prk),b);
            /* Equality is preserved for each coordinate across plaintexts,
               not actual nibble values. Check with a second plaintext. */
            uint8_t plain2[16],a2[16],b2[16];
            for(int i=0;i<16;++i) plain2[i]=(uint8_t)((v*9+i*11+k*5+1)&15);
            memcpy(a2,plain2,16); small_aes_encrypt(a2,rk);
            pre_final_to_virtual_ciphertext(fast_pre_final(pack_state(plain2),prk),b2);
            if(get_passive_inverse_diagonal_mask(a,a2)!=get_passive_inverse_diagonal_mask(b,b2)) return 0;
        }
    }
    return 1;
}

/* ============================================================
   Count number of passive inverse diagonals.
   ============================================================ */

static inline int popcount4(uint8_t x)
{
    return
        ((x >> 0) & 1) +
        ((x >> 1) & 1) +
        ((x >> 2) & 1) +
        ((x >> 3) & 1);
}


/* ============================================================
   Counter indices
   ============================================================ */

enum
{
    C_D0 = 0,
    C_D1,
    C_D2,
    C_D3,

    C_D0_D1,
    C_D0_D2,
    C_D0_D3,
    C_D1_D2,
    C_D1_D3,
    C_D2_D3,

    C_EXACTLY_1_PASSIVE,
    C_EXACTLY_2_PASSIVE,

    C_AT_LEAST_1_PASSIVE,
    C_AT_LEAST_2_PASSIVE,
    C_SPECIFIED_0, C_EXACTLY_0, C_AT_LEAST_0, C_EXACTLY_3_PASSIVE
};


static const char *COUNTER_NAMES[NUM_COUNTERS] =
{
    "D0 passive; D1,D2,D3 free",
    "D1 passive; D0,D2,D3 free",
    "D2 passive; D0,D1,D3 free",
    "D3 passive; D0,D1,D2 free",

    "D0,D1 passive; D2,D3 free",
    "D0,D2 passive; D1,D3 free",
    "D0,D3 passive; D1,D2 free",
    "D1,D2 passive; D0,D3 free",
    "D1,D3 passive; D0,D2 free",
    "D2,D3 passive; D0,D1 free",

    "Exactly 1 passive + 3 active",
    "Exactly 2 passive + 2 active",

    "At least 1 passive",
    "At least 2 passive",
    "0 specified passive; all free",
    "Exactly 0 passive + 4 active",
    "At least 0 passive",
    "Exactly 3 passive + 1 active"
};


/* ============================================================
   Update the original 14 counters for one ciphertext pair.
   ============================================================ */

static inline void update_counters(
    uint64_t counters[NUM_COUNTERS],
    uint8_t mask)
{
    int number_of_passive =
        popcount4(mask);


    /*
     * ========================================================
     * 1a)
     *
     * One SPECIFIED inverse diagonal is passive.
     * The other three inverse diagonals are FREE.
     * ========================================================
     */

    if (mask & 0x1)
        ++counters[C_D0];

    if (mask & 0x2)
        ++counters[C_D1];

    if (mask & 0x4)
        ++counters[C_D2];

    if (mask & 0x8)
        ++counters[C_D3];


    /*
     * ========================================================
     * 1b)
     *
     * Two SPECIFIED inverse diagonals are passive.
     * The other two inverse diagonals are FREE.
     * ========================================================
     */

    if ((mask & 0x3) == 0x3)
        ++counters[C_D0_D1];

    if ((mask & 0x5) == 0x5)
        ++counters[C_D0_D2];

    if ((mask & 0x9) == 0x9)
        ++counters[C_D0_D3];

    if ((mask & 0x6) == 0x6)
        ++counters[C_D1_D2];

    if ((mask & 0xA) == 0xA)
        ++counters[C_D1_D3];

    if ((mask & 0xC) == 0xC)
        ++counters[C_D2_D3];


    /*
     * ========================================================
     * 2a)
     *
     * EXACTLY one passive inverse diagonal.
     * Therefore the other three MUST be active.
     *
     * It does not matter which inverse diagonal is passive.
     * ========================================================
     */

    if (number_of_passive == 1)
        ++counters[C_EXACTLY_1_PASSIVE];


    /*
     * ========================================================
     * 2b)
     *
     * EXACTLY two passive inverse diagonals.
     * Therefore the other two MUST be active.
     *
     * It does not matter which two are passive.
     * ========================================================
     */

    if (number_of_passive == 2)
        ++counters[C_EXACTLY_2_PASSIVE];
    if (number_of_passive == 3)
        ++counters[C_EXACTLY_3_PASSIVE];


    /*
     * ========================================================
     * 3a)
     *
     * AT LEAST one passive inverse diagonal.
     *
     * Thus:
     *   1 passive
     *   2 passive
     *   3 passive
     *   4 passive
     *
     * are all accepted.
     * ========================================================
     */

    if (number_of_passive >= 1)
        ++counters[C_AT_LEAST_1_PASSIVE];


    /*
     * ========================================================
     * 3b)
     *
     * AT LEAST two passive inverse diagonals.
     *
     * Thus:
     *   2 passive
     *   3 passive
     *   4 passive
     *
     * are all accepted.
     * ========================================================
     */

    if (number_of_passive >= 2)
        ++counters[C_AT_LEAST_2_PASSIVE];
}


/* ============================================================
   Main
   ============================================================ */

/* Group by each 16-bit inverse diagonal. Only equal-value groups
 * can contribute to any nonzero-passive event. For m=1 every a<b
 * is valid. Count a pair only at its lowest passive diagonal. */
static void count_grouped(const uint8_t ct[16][16], uint64_t c[NUM_COUNTERS])
{
    static const unsigned pos[4][4]={{0,7,10,13},{1,4,11,14},
                                     {2,5,8,15},{3,6,9,12}};
    for (unsigned d=0; d<4; ++d) {
        uint32_t entries[16];
        for (unsigned a=0; a<16; ++a) {
            unsigned v=0;
            for (unsigned t=0;t<4;++t) v=(v<<4)|ct[a][pos[d][t]];
            uint32_t e=(v<<4)|a;
            unsigned j=a;
            while(j && entries[j-1]>e) { entries[j]=entries[j-1]; --j; }
            entries[j]=e;
        }
        for(unsigned a=0;a<16;++a) {
            for(unsigned b=a+1;b<16 && (entries[a]>>4)==(entries[b]>>4);++b) {
                uint8_t mask=get_passive_inverse_diagonal_mask(ct[entries[a]&15],ct[entries[b]&15]);
                if (!(mask & ((1u<<d)-1u))) update_counters(c,mask);
            }
        }
    }
}

static void count_brute(const uint8_t ct[16][16], uint64_t c[NUM_COUNTERS])
{
    for(int a=0;a<16;++a) for(int b=a+1;b<16;++b)
        update_counters(c,get_passive_inverse_diagonal_mask(ct[a],ct[b]));
}

/* Fast exact m=1 counter: packed 16-bit pre-final columns. */
static inline void count_packed16(const uint64_t ct[16], uint64_t c[NUM_COUNTERS]) {
    uint32_t hist[16]={0};
    for (int a=0;a<16;++a) for(int b=a+1;b<16;++b) {
        uint64_t x=ct[a]^ct[b];
        unsigned mask=((x & UINT64_C(0xffff))==0)
           | (((x & UINT64_C(0xffff0000))==0)<<1)
           | (((x & UINT64_C(0xffff00000000))==0)<<2)
           | (((x & UINT64_C(0xffff000000000000))==0)<<3);
        ++hist[mask];
    }
    for(unsigned mask=1;mask<16;++mask) if(hist[mask]) {
        uint64_t n=hist[mask];
        for(unsigned d=0;d<4;++d) if(mask&(1u<<d)) c[d]+=n;
        if((mask&3)==3)c[C_D0_D1]+=n;
        if((mask&5)==5)c[C_D0_D2]+=n;
        if((mask&9)==9)c[C_D0_D3]+=n;
        if((mask&6)==6)c[C_D1_D2]+=n;
        if((mask&10)==10)c[C_D1_D3]+=n;
        if((mask&12)==12)c[C_D2_D3]+=n;
        unsigned pc=__builtin_popcount(mask);
        if(pc==1)c[C_EXACTLY_1_PASSIVE]+=n;
        if(pc==2)c[C_EXACTLY_2_PASSIVE]+=n;
        if(pc==3)c[C_EXACTLY_3_PASSIVE]+=n;
        c[C_AT_LEAST_1_PASSIVE]+=n;
        if(pc>=2)c[C_AT_LEAST_2_PASSIVE]+=n;
    }
}

/* Sparse-event exact counting: most structures have no passive diagonal.
   Avoid zeroing/scanning a 16-bin histogram for every structure. */
static inline void count_sparse16(const uint64_t ct[16], uint64_t c[NUM_COUNTERS]) {
    for (unsigned a=0;a<15;++a) {
        const uint64_t x0=ct[a];
        for(unsigned b=a+1;b<16;++b) {
            uint64_t x=x0^ct[b];
            unsigned mask=((x & UINT64_C(0xffff))==0)
               | (((x & UINT64_C(0xffff0000))==0)<<1)
               | (((x & UINT64_C(0xffff00000000))==0)<<2)
               | (((x & UINT64_C(0xffff000000000000))==0)<<3);
            if(__builtin_expect(mask==0,1)) continue;
            if(mask&1) ++c[C_D0];
            if(mask&2) ++c[C_D1];
            if(mask&4) ++c[C_D2];
            if(mask&8) ++c[C_D3];
            if((mask&3)==3) ++c[C_D0_D1];
            if((mask&5)==5) ++c[C_D0_D2];
            if((mask&9)==9) ++c[C_D0_D3];
            if((mask&6)==6) ++c[C_D1_D2];
            if((mask&10)==10) ++c[C_D1_D3];
            if((mask&12)==12) ++c[C_D2_D3];
            unsigned pc=__builtin_popcount(mask);
            if(pc==1) ++c[C_EXACTLY_1_PASSIVE];
            if(pc==2) ++c[C_EXACTLY_2_PASSIVE];
            if(pc==3) ++c[C_EXACTLY_3_PASSIVE];
            ++c[C_AT_LEAST_1_PASSIVE];
            if(pc>=2) ++c[C_AT_LEAST_2_PASSIVE];
        }
    }
}

/* m=1: only column 0 varies after round 1. Therefore the contributions
   of columns 1,2,3 in round 2 are identical for all 16 plaintexts.
   Evaluate them once per structure; use the varying column-0 quad lookup
   for each plaintext. Rounds 3 and 4 remain full quad-table rounds. */
static inline void encrypt_structure_packed(const uint8_t fixed[16],
        const uint64_t rk[ROUNDS+1], uint64_t ct[16]) {
    const uint64_t base=pack_state(fixed)^rk[0];
    uint64_t common1=rk[1];
    for(int i=1;i<4;++i) common1 ^= ROUND_QUAD[i][(base>>(16*i))&65535];
    common1 ^= ROUND_T[1][(base>>4)&15];
    common1 ^= ROUND_T[2][(base>>8)&15];
    common1 ^= ROUND_T[3][(base>>12)&15];
    const unsigned k0=(unsigned)(base&15);
    /* ROUND_T[0] affects only the first output column. */
    const uint64_t common2 = rk[2]
        ^ ROUND_QUAD[1][(common1>>16)&65535]
        ^ ROUND_QUAD[2][(common1>>32)&65535]
        ^ ROUND_QUAD[3][common1>>48];
    for(unsigned v=0;v<16;++v) {
        const uint64_t x1=common1^ROUND_T[0][k0^v];
        uint64_t x2=common2^ROUND_QUAD[0][x1&65535];
        x2=fast_round(x2,rk[3]);
        ct[v]=fast_round(x2,rk[4]);
    }
}

static int self_test(void)
{
    uint8_t key[8]={0,1,2,3,4,5,6,7}, rk[ROUNDS+1][16];
    small_aes_key_schedule(key,rk);
    for(unsigned j=0;j<256;++j) {
        uint8_t fixed[16], pt[16][16], ct[16][16];
        uint64_t a[NUM_COUNTERS]={0}, b[NUM_COUNTERS]={0};
        generate_fixed_part(fixed,j,UINT64_C(0x123456789abcdef),123);
        for(unsigned v=0;v<16;++v) {
            generate_plaintext(pt[v],fixed,(uint8_t)v);
            memcpy(ct[v],pt[v],16);
            small_aes_encrypt(ct[v],rk);
        }
        for(unsigned x=0;x<16;++x) for(unsigned y=x+1;y<16;++y)
            for(unsigned t=0;t<16;++t)
                if ((pt[x][t]!=pt[y][t]) != (t==0)) return 0;
        count_grouped(ct,a); count_brute(ct,b);
        if(memcmp(a,b,sizeof a)) return 0;
        uint8_t fast_ct[16][16];
        uint64_t packed_rk[ROUNDS+1];
        for(int r=0;r<=ROUNDS;++r) packed_rk[r]=pack_state(rk[r]);
        for(unsigned v=0;v<16;++v)
            pre_final_to_virtual_ciphertext(fast_pre_final(pack_state(pt[v]),packed_rk),fast_ct[v]);
        uint64_t fast_counts[NUM_COUNTERS]={0};
        count_grouped(fast_ct,fast_counts);
        if(memcmp(a,fast_counts,sizeof a)) return 0;
        uint64_t packed_ct[16], packed_counts[NUM_COUNTERS]={0};
        uint64_t shared_ct[16];
        encrypt_structure_packed(fixed,packed_rk,shared_ct);
        for(unsigned v=0;v<16;++v) {
            uint64_t reference=fast_pre_final(pack_state(pt[v]),packed_rk);
            if(shared_ct[v]!=reference) return 0;
        }
        encrypt_structure_packed(fixed,packed_rk,packed_ct);
        count_sparse16(packed_ct,packed_counts);
        if(memcmp(a,packed_counts,sizeof a)) return 0;
        uint64_t old_counts[NUM_COUNTERS]={0};
        count_packed16(packed_ct,old_counts);
        if(memcmp(old_counts,packed_counts,sizeof old_counts)) return 0;
    }
    /* Deliberately overlapping diagonal collisions test deduplication. */
    uint8_t ct[16][16]={{0}};
    uint64_t a[NUM_COUNTERS]={0},b[NUM_COUNTERS]={0};
    for(unsigned v=0;v<16;++v) ct[v][0]=(uint8_t)v;
    count_grouped(ct,a); count_brute(ct,b);
    return memcmp(a,b,sizeof a)==0;
}

static void report(const char *label, const uint64_t c[NUM_COUNTERS], uint64_t n)
{
    uint64_t values[NUM_COUNTERS];
    memcpy(values,c,sizeof values);
    values[C_SPECIFIED_0]=n;
    values[C_EXACTLY_0]=n-c[C_AT_LEAST_1_PASSIVE];
    values[C_AT_LEAST_0]=n;
    static const int order[NUM_COUNTERS]={C_SPECIFIED_0,0,1,2,3,4,5,6,7,8,9,C_EXACTLY_0,C_EXACTLY_1_PASSIVE,C_EXACTLY_2_PASSIVE,C_AT_LEAST_0,C_AT_LEAST_1_PASSIVE,C_AT_LEAST_2_PASSIVE,C_EXACTLY_3_PASSIVE};
    printf("\n%s | Pairs=%" PRIu64 "\n",label,n);
    for(int i=0;i<NUM_COUNTERS;++i) {
        int k=order[i];
        double p=(double)values[k]/(double)n;
        printf("%2d. %-38s count=%" PRIu64 " p=%.17g log2(p)=%.15f\n",
               i+1,COUNTER_NAMES[k],values[k],p,values[k]?log2(p):-INFINITY);
    }
    fflush(stdout);
}

int main(void)
{
    open_result_log();
    init_round_tables();
    init_quad_tables();
    if (!validate_fast_cipher()) { fprintf(stderr,"Packed cipher self-test FAILED\n"); return 1; }
    puts("Packed cipher self-test passed: 8 keys x 256 paired plaintexts");
    if (!self_test()) { fprintf(stderr,"Structure/grouping self-test FAILED\n"); return 1; }
    puts("Structure/grouping self-test passed (256 structures, brute-force, packed equivalence + overlap test)");
    uint32_t seed=RNG_SEED;
    init_prng(seed);
    omp_set_dynamic(0); omp_set_num_threads(NUM_THREADS);
    #pragma omp parallel
    {
        #pragma omp single
        printf("OpenMP threads: %d | seed=%" PRIu32 "\n",omp_get_num_threads(),seed);
    }
    const uint64_t pairs_per_key=NUM_STRUCTURES*120;
    uint64_t total[NUM_COUNTERS]={0};
    printf("Counting method: quad-table x4 + sparse16 (shared first TWO rounds)\n");
    /* Original alternative remains available for self-tests. */
    /* printf("Counting method: %s (packed T-table / 4 rounds)\n",
#ifdef USE_BRUTE_FORCE
        "brute-force"
#else
        "grouped"
#endif
    ); */
    printf("Small-AES rounds=%d keys=%d structures/key=%" PRIu64 " pairs/key=%" PRIu64 "\n",ROUNDS,NUM_KEYS,NUM_STRUCTURES,pairs_per_key);
    for(int k=0;k<NUM_KEYS;++k) {
        uint8_t key[KEY_BYTES], rk[ROUNDS+1][STATE_NIBBLES];
        for(int i=0;i<KEY_BYTES;++i) key[i]=(uint8_t)next_prng();
        small_aes_key_schedule(key,rk);
        uint64_t mul=(uint64_t)next_prng()<<32; mul|=next_prng(); mul|=1;
        uint64_t offset=(uint64_t)next_prng()<<32; offset|=next_prng();
        uint64_t packed_rk[ROUNDS+1];
        for(int r=0;r<=ROUNDS;++r) packed_rk[r]=pack_state(rk[r]);
        uint64_t counts[NUM_COUNTERS]={0};
        double start=omp_get_wtime();
        printf("KEY %d/%d | master key=",k+1,NUM_KEYS);
        for(int i=0;i<KEY_BYTES;++i) printf("%02x",(unsigned)key[i]);
        printf("\n"); fflush(stdout);
        for(unsigned stage=0;stage<4;++stage) {
            uint64_t begin=NUM_STRUCTURES*stage/4, end=NUM_STRUCTURES*(stage+1)/4;
            #pragma omp parallel
            {
                uint64_t local[NUM_COUNTERS]={0};
                #pragma omp for schedule(static)
                for(uint64_t j=begin;j<end;++j) {
                                         uint8_t fixed[16];
                     uint64_t ct[16];
                     generate_fixed_part(fixed,j,mul,offset);
                     encrypt_structure_packed(fixed,packed_rk,ct);
                     count_sparse16(ct,local);
                }
                #pragma omp critical
                for(int i=0;i<NUM_COUNTERS;++i) counts[i]+=local[i];
            }
            double elapsed=omp_get_wtime()-start;
            printf("KEY %d/%d | Progress: %u%% | Structures=%" PRIu64 "/%" PRIu64 " | Elapsed=%.1f s | ETA=%.1f s\n",k+1,NUM_KEYS,25*(stage+1),end,NUM_STRUCTURES,elapsed,elapsed*(3-stage)/(stage+1));
            fflush(stdout);
        }
        if (counts[C_AT_LEAST_1_PASSIVE] > pairs_per_key || counts[C_AT_LEAST_1_PASSIVE] != counts[C_EXACTLY_1_PASSIVE]+counts[C_AT_LEAST_2_PASSIVE] || counts[C_AT_LEAST_2_PASSIVE]<counts[C_EXACTLY_2_PASSIVE]) { fprintf(stderr,"Counter consistency failure\n"); return 1; }
        for(int i=0;i<NUM_COUNTERS;++i) total[i]+=counts[i];
        char label[64]; snprintf(label,sizeof label,"KEY %d FINISHED",k+1);
        report(label,counts,pairs_per_key);
    }
    report("ALL KEYS FINISHED",total,pairs_per_key*(uint64_t)NUM_KEYS);
    return 0;
}

