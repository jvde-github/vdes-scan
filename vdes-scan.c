/* Copyright (c) 2026 jvde.github

   This program is free software: you can redistribute it and/or modify it under the terms of the
   GNU General Public License as published by the Free Software Foundation, either version 3 of the
   License, or (at your option) any later version. It comes WITHOUT ANY WARRANTY; see the file LICENSE. */

/* vdes-scan: finds VDES bursts (ASM, VDE-TER and what satellites send down, VDE-SAT) and DSC calls
   in raw IQ, says what each one is and how it has to be decoded, and decodes the ones it can.

   usage: vdes-scan -s <sample rate> [-c <centre frequency>] [-f cs16|cu8] [-o <folder>] <file>

     -s   sample rate of the input
     -c   where the input is tuned, in Hz or in MHz (157.2375); 162 MHz if not given
     -f   sample format; taken from the file name if not given
            cs16  I and Q as 16-bit numbers, in the byte order of this machine (low byte first on a PC, a Mac, a Pi)
            cu8   I and Q as bytes with zero at 127.5, as rtl_sdr writes them
     -o   every burst found is also written to this folder as IQ, cut from the input as it came
     file the recording, or - for standard input (from rtl_sdr for instance; -f is then needed)

   Every channel that lies within the input is scanned. The exit status is 0 if all went well and
   1 if the input could not be read or a burst could not be written.

   VDES (ITU-R M.2092). Each channel is shifted to zero and filtered to 5 samples a symbol. Every
   burst starts with the same 27 symbols, the sync word: a 1, a Barker code of 13 and the same code
   upside down. It is looked for as a double Barker detector: the two halves are matched one by one
   and their sizes added. The 16 symbols behind it are the link ID, which tells how the rest is
   sent; they are compared with the 64 words there are. The formats in pi/4-QPSK with error
   correction (link ID 5, 6, 7, 11, 17) are then decoded: carrier from the fourth power of the whole
   burst, phase followed by four-way decisions, turbo decoder, CRC-32.

   VDE-SAT (Annex 5 of M.2092). What a satellite sends down has sync words of its own, which come
   back at a fixed distance all through a burst, and no link ID. Those bursts are found by their
   sync words, whatever the carrier offset, and told apart by that distance. None is decoded.

   DSC (ITU-R M.493, channel 70). A call is a step in the power on the channel: that opens a gate.
   What comes through is turned into audio twice, by an FM discriminator and against the carrier
   itself, and both are read the plain way: the two tones compared over each bit, characters,
   error check.

   THE STANDARDS. The code was checked against the editions in force at the end of 2026:

     VDES   Recommendation ITU-R M.2092-2 (02/2026). Below, "A2-1.2.4" is a section of it, and
            "table 8" or "figure 11" a table or figure of it.
     DSC    Recommendation ITU-R M.493-16 (12/2023). In the DSC part, "M.493 3.3" is a section of
            its Annex 1 and "table A1-3" a table of it.

   What is sent is laid down in those two; how to receive it is not. So every table and every rule
   for what a burst or a call looks like carries its reference below, and everything about finding
   and demodulating (filters, detectors, thresholds, carrier and phase) is this program's own.

   From the standard, and the same as its tables:
     - channels and their frequencies (figure 2, tables 15, 47 and 64)
     - sync word, bit mapping, link ID words (tables 1, 2, 3, figure 11)
     - symbol rates, roll-off, symbols a burst, bits out, dB needed (tables 7 and 8)
     - turbo code, the bits left out of it, CRC-32, scrambler (A2-1.2.4 to A2-1.2.6, tables 4, 5, 6)
     - VDE-TER messages: types, lengths, the two short data messages (tables 35, 40, 41)
     - VDE-SAT, satellite to ship: sync words, formats, Gold codes, channels (tables 1, 10, 11, 62
       and 64, A5-2.5.2, A5-2.10)
     - DSC: tones and speed, the ten-bit code, phasing, formats, end characters, error check, the
       layout of each kind of call (M.493 1 to 10, tables A1-1 to A1-7)

   In the standard, but only told apart here and not decoded:
     - link ID 1, 2, 3: ASM without error correction
     - link ID 12 to 16, 18, 19: 8-PSK and 16-QAM, and link ID 14, whose line of table 4 is not built in
     - link ID 48 (ASM, kept for later use) and 35 to 38 (kept for radio navigation, no data format)
     - of the VDE-TER messages all but the two short data ones: their content is printed as it is
     - every burst from a satellite: found and named, nothing of it decoded
     - what an ASM burst holds (A3-7): printed as it is
     - the expansion that may follow a DSC call with a finer position (ITU-R M.821, table A1-4.11)

   In the standard and not here at all:
     - what ships send up to a satellite (ASM-SAT and the other leg of VDE-SAT, Annex 5)
     - DSC on MF and HF (100 bits a second)
     - sending, and all the rules for who may send when

   Not in the standard: the sentences. $VEEDM is laid out as in an IALA guideline that was
   withdrawn, !AIASM is a name of our own (see vde_nmea and asm_nmea below). Nor what the data of a
   VDE-TER segment means: that is read by IALA recommendation R1027 (see content below). */

#include <complex.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846

typedef float complex cf;

/* ================================================================================================
   Settings
   ================================================================================================ */

#define SPS 5               /* samples a symbol behind the channel filter */
#define FILTER_SPAN 4       /* the channel filter reaches this many symbols to each side */
#define FILTER_PHASES 32    /* timing steps of the channel filter between two of its input samples */
#define RING 16384          /* filtered samples kept per channel: a power of two above the longest burst */
#define BLOCK 65536         /* input samples read at a time */
#define SEARCH_HZ 2000.     /* a carrier this far off to either side is still found. A sender may be
                               3 ppm off (tables 13 and 16), which is 490 Hz; the rest is for the receiver */

#define SYNC_SYMBOLS 27     /* the sync word (table 1) */
#define LINK_SYMBOLS 16     /* the link ID word behind it (A2-1.2.3.4) */
#define KNOWN_SYMBOLS 43    /* both together: what is known of a burst before it is decoded */

/* a burst is reported when all three scores, each between 0 and 1, reach their line */
#define SYNC_LINE .45       /* the double Barker match */
#define LINK_LINE .45       /* sync word and link ID word together */
#define LINK_LINE_STRONG .1 /* added for a format that needs more than 3 dB: weaker it could not be decoded anyway */
#define ALONE_LINE .35      /* the link ID symbols on their own */

static double fs;                   /* sample rate of the input, Hz */
static double centre = 162.0e6;     /* where the input is tuned, Hz */

/* -o: the last `held` samples of the input as they were read, `width` bytes each, as a ring */
static const char *folder, *format;
static unsigned char *recent;
static long long held, total;
static int width;

static int failed;                  /* the input could not be read or a burst not written: the exit status says so */

/* ================================================================================================
   Channels and link IDs
   ================================================================================================ */

typedef struct {
    /* what the channel is */
    const char *name;
    double hz;              /* its centre frequency */
    int rate;               /* symbols a second */
    double roll;            /* roll-off of the pulse shape */
    int khz;                /* channel bandwidth */
    int is_dsc;             /* channel 70: rate and roll then only set its filter (4.8 kHz to each
                               side) and the 48 kS/s it is read at */
    int is_sat;             /* a channel satellites send on: rate is then chips a second */

    /* front end: shift to zero, average down, channel filter */
    double complex osc, turn;   /* the oscillator that shifts the channel to zero, and its step a sample */
    int dec, have;              /* input samples averaged into one, and how many the average under way holds */
    cf up, down, last;          /* that average: its rising half, its falling half, the rising half before */
    cf *in;                     /* averaged samples waiting for the filter */
    long long base;             /* which averaged sample in[0] is, counted from the start */
    int kept;                   /* how many `in` holds */
    float *filter;              /* the channel filter, once for each timing step */
    int half, taps;             /* its reach to each side and its length, in averaged samples */
    double step;                /* averaged samples per filtered sample */
    long long made;             /* filtered samples made so far */

    /* VDES detector */
    cf y[RING];                 /* the filtered samples */
    float sync[RING];           /* double Barker score of a sync word starting at each sample */
    int bin[RING];              /* and the carrier offset that gave it */
    cf (*ref)[SYNC_SYMBOLS];    /* the sync word at each carrier offset tried */
    int bins;
    double spacing;             /* Hz between two of those offsets */
    long long ended;            /* filtered sample at which the input ended */
    long long found, good;      /* bursts found and bursts decoded */

    /* VDE-SAT detector */
    struct sat *sat;            /* the bursts on trial */
    float *sat_ref[4];          /* per kind of sync word: its chips at the start of a burst, once for each code */
    float *sat_re, *sat_im;     /* the filtered samples, laid out for the search (see sat_sample) */

    struct {                    /* a burst under way: reported when all of it is in */
        int on;
        int link, id;           /* its row in LINKS and its link ID */
        double t;               /* filtered sample of its first symbol */
        long long stop, report; /* its last symbol, and when it is reported */
        double hz;              /* carrier offset */
        float sync, score, alone, energy;
    } hit;
} channel;

/* The channels of VDES on land, and channel 70. Frequencies: figure 2 (A1-2.3) and table 15 for
   ASM 1 and ASM 2, which figure 2 also numbers 2027 and 2028. The 25 kHz channels are those of
   Appendix 18 of the Radio Regulations; two or four of them side by side make a 50 or a 100 kHz
   channel, named as in tables 47 and 64 (2284 = 2024 + 2084 + 2025 + 2085). Symbol rate, roll-off
   and bandwidth: table 7 for ASM, table 8 for VDE-TER.

   Satellites send down on the six channels of table 64, the default bulletin board: 2226 and 1226
   (2026 + 2086 and 1026 + 1086, which are theirs alone), the two channels of 100 kHz that they
   share with the land, and two of 150 kHz, which table 64 calls 2225 and 1225 again. Chip rate
   and roll-off: tables 10 and 11. What ships send up to them is not looked for. */
static channel CH[] = {
    /* name     Hz          symbols/s  roll-off  kHz */
    {"ASM 1", 161.9500e6,  9600, .35,  16},
    {"ASM 2", 162.0000e6,  9600, .35,  16},
    {"2024",  161.8000e6, 19200, .30,  25},     /* VDE-TER, upper leg */
    {"2084",  161.8250e6, 19200, .30,  25},
    {"2025",  161.8500e6, 19200, .30,  25},
    {"2085",  161.8750e6, 19200, .30,  25},
    {"2224",  161.8125e6, 38400, .30,  50},
    {"2225",  161.8625e6, 38400, .30,  50},
    {"2284",  161.8375e6, 76800, .30, 100},
    {"1024",  157.2000e6, 19200, .30,  25},     /* VDE-TER, lower leg, 4.6 MHz down */
    {"1084",  157.2250e6, 19200, .30,  25},
    {"1025",  157.2500e6, 19200, .30,  25},
    {"1085",  157.2750e6, 19200, .30,  25},
    {"1224",  157.2125e6, 38400, .30,  50},
    {"1225",  157.2625e6, 38400, .30,  50},
    {"1284",  157.2375e6, 76800, .30, 100},
    {"70",    156.5250e6,  9600, .35,  25, 1},  /* DSC */
    {"2226",     161.9125e6,  33600, .25,  50, 0, 1},   /* VDE-SAT, satellite to ship */
    {"1226",     157.3125e6,  33600, .25,  50, 0, 1},
    {"2284 sat", 161.8375e6,  72000, .25, 100, 0, 1},
    {"1284 sat", 157.2375e6,  72000, .25, 100, 0, 1},
    {"2225 sat", 161.8625e6, 112800, .25, 150, 0, 1},
    {"1225 sat", 157.2625e6, 112800, .25, 150, 0, 1},
};
#define CHANNELS ((int)(sizeof CH / sizeof *CH))

/* The link IDs a station on land or a ship may send: table 7 (ASM) and table 8 (VDE-TER), row by row:
     data    "Net symbols/burst"
     per     "Bits / symbol"
     out     "FEC output bits": what comes out of the decoder, of which the last 32 are the CRC
     turbo   "FEC rate"
     needs   "Es/N0 on AWGN (dB)"
   The standard marks 12 to 16, 18 and 48 as "defined for future use, optional", and 35 to 38 as
   "not for communications, reserved for future radio navigation": those four share the bursts of
   11, 12, 17 and 18 but have no data format, so `out` is 0; their `needs` is that of the column
   they stand in, and only sets how sure a find has to be. Link ID 48 shares the column of 5.
   Not here: 4 (ASM by satellite) and 20 to 24 (ship to satellite, table 9); 8, 9, 10 have a line
   in table 4 but no burst format since M.2092-2. What satellites send, 25 to 34, 41 and 42, has
   no link ID word and a table of its own: SATS, further down. */
static const struct {
    int id;
    int rate;               /* symbol rate that carries it */
    int data;               /* symbols behind the link ID */
    int per;                /* bits a symbol */
    int out;                /* bits out of the decoder, CRC included; 0: no data format */
    const char *kind, *modulation;
    const char *turbo;      /* rate of the turbo code, or none */
    double needs;           /* dB a symbol it needs */
} LINKS[] = {
    { 1,  9600,  197, 2,  384, "ASM, 1 slot",  "pi/4-QPSK", NULL,  11.0},
    { 2,  9600,  453, 2,  896, "ASM, 2 slots", "pi/4-QPSK", NULL,  11.0},
    { 3,  9600,  709, 2, 1408, "ASM, 3 slots", "pi/4-QPSK", NULL,  11.0},
    { 5,  9600,  197, 2,  288, "ASM, 1 slot",  "pi/4-QPSK", "3/4",  5.3},
    { 6,  9600,  453, 2,  672, "ASM, 2 slots", "pi/4-QPSK", "3/4",  5.0},
    { 7,  9600,  709, 2, 1056, "ASM, 3 slots", "pi/4-QPSK", "3/4",  4.8},
    {48,  9600,  197, 2,  288, "ASM, 1 slot, a link ID kept for later use", "pi/4-QPSK", "3/4", 5.3},
    {11, 19200,  437, 2,  432, "VDE-TER",      "pi/4-QPSK", "1/2",  1.0},
    {35, 19200,  437, 2,    0, "VDE-TER, a link ID kept for radio navigation", "pi/4-QPSK", NULL, 1.0},
    {12, 19200,  437, 3,  972, "VDE-TER",      "8-PSK",     "3/4",  7.9},
    {36, 19200,  437, 3,    0, "VDE-TER, a link ID kept for radio navigation", "8-PSK", NULL, 7.9},
    {13, 19200,  437, 4, 1296, "VDE-TER",      "16-QAM",    "3/4", 10.2},
    {14, 38400,  917, 2,  896, "VDE-TER",      "pi/4-QPSK", "1/2",  1.0},
    {15, 38400,  917, 3, 2016, "VDE-TER",      "8-PSK",     "3/4",  7.9},
    {16, 38400,  917, 4, 2688, "VDE-TER",      "16-QAM",    "3/4", 10.2},
    {17, 76800, 1877, 2, 1872, "VDE-TER",      "pi/4-QPSK", "1/2",  1.0},
    {37, 76800, 1877, 2,    0, "VDE-TER, a link ID kept for radio navigation", "pi/4-QPSK", NULL, 1.0},
    {18, 76800, 1877, 3, 4032, "VDE-TER",      "8-PSK",     "3/4",  7.9},
    {38, 76800, 1877, 3,    0, "VDE-TER, a link ID kept for radio navigation", "8-PSK", NULL, 7.9},
    {19, 76800, 1877, 4, 5616, "VDE-TER",      "16-QAM",    "3/4", 10.2},
};
#define LINK_COUNT ((int)(sizeof LINKS / sizeof *LINKS))

/* ================================================================================================
   Small helpers
   ================================================================================================ */

static void *need(size_t bytes) {
    void *p = calloc(bytes, 1);
    if (!p) {
        fprintf(stderr, "out of memory\n");
        exit(1);
    }
    return p;
}

static float power(cf v) {
    return crealf(v) * crealf(v) + cimagf(v) * cimagf(v);
}

/* a filtered sample of a channel as seconds into the input */
static double seconds(const channel *c, double sample) {
    return (sample * c->step * c->dec - 1) / fs;
}

/* the filtered signal of a channel at a point between two samples */
static cf between(const channel *c, double x) {
    long long i = (long long)floor(x);
    float f = x - i;
    return c->y[i & (RING - 1)] * (1 - f) + c->y[(i + 1) & (RING - 1)] * f;
}

/* the text behind number v in a list such as {"92 short data", "93 ..."} */
static const char *named(const char **list, int n, int v) {
    for (int i = 0; i < n; i++)
        if (atoi(list[i]) == v) return strchr(list[i], ' ') + 1;
    return "unknown";
}
#define NAMED(list, v) named(list, sizeof list / sizeof *list, v)

/* -o: a stretch of the input as it came in, 1 ms more to each side. A DSC call gets 0.7 s in front:
   its sender is on the air well before the call, and without the quiet before that the gate would
   not open when the file is read again. */
static void save(const channel *c, const char *what, double when, double length) {
    char path[1024], name[16];
    int j = 0;
    for (const char *p = c->name; *p; p++)
        if (*p != ' ') name[j++] = *p;
    name[j] = 0;
    int fits = snprintf(path, sizeof path, "%s/burst_%09.4f_%s_%s_%.4fMHz_%.0f.%s", folder, when, name, what, centre / 1e6,
                        fs, format) < (int)sizeof path;

    long long from = (long long)((when - (c->is_dsc ? .7 : .001)) * fs), to = (long long)((when + length + .001) * fs);
    if (from < total - held) from = total - held;
    if (from < 0) from = 0;
    if (to > total) to = total;

    FILE *f = fits ? fopen(path, "wb") : NULL;
    int written = f != NULL;
    for (long long i = from, n; written && i < to; i += n) {     /* up to where the ring wraps, then the rest */
        n = to - i < held - i % held ? to - i : held - i % held;
        written = fwrite(recent + i % held * width, width, n, f) == (size_t)n;
    }
    if (f && fclose(f)) written = 0;
    if (!written) {
        fprintf(stderr, "cannot write %s\n", path);
        failed = 1;
        return;
    }
    printf("  saved:  %s\n", path);
}

/* ================================================================================================
   VDES: what is known of every burst
   ================================================================================================ */

static cf HEAD[SYNC_SYMBOLS];           /* the sync word as symbols */
static cf WORD[64][LINK_SYMBOLS];       /* the 64 link ID words as symbols */

/* pi/4-QPSK: two bits make one of four points, and every other symbol of a burst is turned an eighth.
   Figure 11 and A2-1.2.9: the first bit sets the sign of I and the second that of Q, a 1 being
   plus. Symbol 0 of a burst, the first of the sync word, lies on the diagonals (11 at 45 degrees);
   symbol 1 on the axes (11 at 0 degrees), and so on in turn through link ID and data. */
static cf symbol(int b0, int b1, int n) {
    cf point = ((2 * b0 - 1) + I * (2 * b1 - 1)) * (float)sqrt(.5);
    return point * (n & 1 ? cexpf(-I * (float)PI / 4) : 1);
}

static void known_symbols(void) {
    /* table 1, the word for ASM and VDE-TER on land: a 1, Barker 13, Barker 13 upside down. A 1 is
       sent as the bits 11 and a 0 as 00 (A2-1.2.3.3), so each symbol carries one bit of it */
    static const char *sync = "111111001101010000011001010";
    /* A2-1.2.3.4: the link ID's six bits, the highest first, pick rows of the matrix of table 2 (a
       Reed-Muller code); the rows are added up and the scrambling word is added: 32 bits, 16
       symbols. That gives the 64 words of table 3. */
    static const char *rows[6] = {"10000010111010011110100110010110", "01000001110101011101010101010101",
                                  "00100011101100110011001100110011", "00010011000011111000111100001111",
                                  "00001000011111110000000011111111", "00000100000000000111111111111111"};
    static const char *scramble = "11000010111000101000111001001111";

    for (int n = 0; n < SYNC_SYMBOLS; n++) HEAD[n] = symbol(sync[n] - '0', sync[n] - '0', n);

    for (int id = 0; id < 64; id++) {
        int w[32];
        for (int i = 0; i < 32; i++) {
            w[i] = scramble[i] - '0';
            for (int k = 0; k < 6; k++)
                if (id >> (5 - k) & 1) w[i] ^= rows[k][i] - '0';
        }
        for (int n = 0; n < LINK_SYMBOLS; n++) WORD[id][n] = symbol(w[2 * n], w[2 * n + 1], SYNC_SYMBOLS + n);
    }
}

/* ================================================================================================
   Front end: one channel out of the wide input
   ================================================================================================ */

/* Nothing in this part comes from the standard but the pulse: "the baseband shall employ a root
   raised cosine filter" (tables 7 and 8), roll-off 0.35 for ASM and 0.3 for VDE-TER. */

/* root raised cosine pulse, t in symbols, roll-off a */
static double rrc(double t, double a) {
    if (fabs(t) < 1e-9) return 1 - a + 4 * a / PI;
    if (fabs(fabs(4 * a * t) - 1) < 1e-9)
        return a / sqrt(2) * ((1 + 2 / PI) * sin(PI / (4 * a)) + (1 - 2 / PI) * cos(PI / (4 * a)));
    return (sin(PI * t * (1 - a)) + 4 * a * t * cos(PI * t * (1 + a))) / (PI * t * (1 - 16 * a * a * t * t));
}

static void sat_setup(channel *c);

/* gets a channel ready; 0 if it does not lie within the input */
static int setup(channel *c) {
    double off = c->hz - centre;
    if (fabs(off) + (1 + c->roll) * c->rate / 2 > fs / 2) return 0;

    c->turn = cexp(-2 * PI * I * off / fs);
    c->osc = 1;

    /* average down first, to 16 samples a symbol or a little more. A satellite channel is only
       searched for sync words: 8 will do there, and its filter then costs a quarter. */
    double least = (c->is_sat ? 8. : 16.) * c->rate;
    c->dec = fs / least < 1 ? 1 : (int)(fs / least);
    double sps = fs / c->dec / c->rate;

    /* the channel filter is the pulse the sender used. It also brings the signal to SPS samples a
       symbol, so it is needed at points between its input samples: one copy for each timing step */
    c->step = sps / SPS;
    c->half = (int)ceil(FILTER_SPAN * sps);
    c->taps = 2 * c->half + 1;
    c->filter = need(sizeof(float) * FILTER_PHASES * c->taps);
    for (int p = 0; p < FILTER_PHASES; p++) {
        float *h = c->filter + p * c->taps;
        double sum = 0;
        for (int j = 0; j < c->taps; j++) sum += h[j] = rrc((j - c->half - (double)p / FILTER_PHASES) / sps, c->roll);
        for (int j = 0; j < c->taps; j++) h[j] /= sum;
    }

    c->in = need((c->taps + BLOCK / c->dec + 8) * sizeof(cf));
    c->base = -c->half;
    c->kept = c->half;
    c->ended = LLONG_MAX;
    if (c->is_dsc) return 1;
    if (c->is_sat) {
        sat_setup(c);
        return 1;
    }

    /* one sync word detector for each carrier offset: a half of 13 symbols loses 1 dB when the
       carrier is 0.02 of the symbol rate off, so they stand 0.04 apart */
    int side = (int)ceil(SEARCH_HZ / (.04 * c->rate) - .5);
    c->bins = 2 * side + 1;
    c->spacing = 2 * SEARCH_HZ / c->bins;
    c->ref = need(sizeof(*c->ref) * c->bins);
    for (int b = 0; b < c->bins; b++)
        for (int k = 0; k < SYNC_SYMBOLS; k++)
            c->ref[b][k] = conjf(HEAD[k] * cexp(2 * PI * I * (b - side) * c->spacing * k / c->rate));
    return 1;
}

static void detect(channel *c, cf v);
static void dsc_sample(channel *c, cf v);
static void sat_sample(channel *c, cf v);

/* a block of input for one channel */
static void feed(channel *c, const cf *x, int n) {
    /* shift to zero and average `dec` samples into one. The weights rise and fall over two steps
       (a triangle): what folds onto the channel is then twice as far down in dB as with a plain average */
    /* (on copies of the channel's own numbers: the loop is where most of the time goes, and it is
       much faster when the compiler can keep them at hand) */
    double complex osc = c->osc, turn = c->turn;
    cf up = c->up, down = c->down, last = c->last, *in = c->in + c->kept;
    int have = c->have, dec = c->dec;
    for (int i = 0; i < n; i++) {
        cf v = x[i] * (cf)osc;
        osc *= turn;
        up += v * (float)(have + 1);
        down += v * (float)(dec - 1 - have);
        if (++have == dec) {
            *in++ = (last + down) / ((float)dec * dec);
            last = up;
            up = down = 0;
            have = 0;
        }
    }
    c->osc = osc / cabs(osc);
    c->up = up;
    c->down = down;
    c->last = last;
    c->have = have;
    c->kept = (int)(in - c->in);

    /* the channel filter, for as many filtered samples as the input now allows */
    for (;;) {
        double tau = c->made * c->step;         /* where this filtered sample lies among the averaged ones */
        long long m = (long long)floor(tau);
        int p = (int)((tau - m) * FILTER_PHASES + .5);
        if (p == FILTER_PHASES) {
            p = 0;
            m++;
        }
        if (m + c->half >= c->base + c->kept) break;

        const float *s = (const float *)(c->in + (m - c->half - c->base)), *h = c->filter + p * c->taps;
        float re = 0, im = 0;
        for (int j = 0; j < c->taps; j++) {
            re += s[2 * j] * h[j];
            im += s[2 * j + 1] * h[j];
        }
        if (c->is_dsc) dsc_sample(c, re + I * im);
        else if (c->is_sat) sat_sample(c, re + I * im);
        else detect(c, re + I * im);
        c->made++;
    }

    /* drop the averaged samples the filter has passed */
    long long drop = (long long)floor(c->made * c->step) - c->half - 1 - c->base;
    if (drop > 0) {
        memmove(c->in, c->in + drop, (c->kept - drop) * sizeof(cf));
        c->kept -= drop;
        c->base += drop;
    }
}

/* ================================================================================================
   VDES decoder: turbo code and CRC
   ================================================================================================ */

/* The sender (A2-1.2.3.5, figure 6): data bytes, highest bit first, with the CRC behind them ->
   turbo code -> scrambler -> two bits a symbol. This part undoes the turbo code and checks the CRC.

   The turbo code (A2-1.2.4, figure 7): the bits go through a small code with 8 states, and in
   another order through the same code again. Each gives the bit itself and two check bits, six
   outputs in all for every bit: X Y0 Y1 X' Y'0 Y'1. Only some of them are sent. */

#define MAX_SYMBOLS 1920    /* symbols in the longest burst, sync word included */
#define MAX_BITS 1872       /* bits into the longest turbo code */

/* Which of the six outputs are sent, for each bit in turn: the patterns of table 5 by their number
   there. A pattern is used over and over until the bits are through. */
#define PATTERN_6 "110000100010"                            /* rate 1/2 */
#define PATTERN_8 "101000100000100000100000100000100001"    /* rate 3/4 */

/* The same for the six steps that bring both codes back to state 0, three for the first code and
   then three for the second: the patterns of table 6 by their number there. Both send 10 bits. */
#define TAIL_6A "110000110000100000000110000110000100"
#define TAIL_8B "101000101000100000000101000101000100"

/* The lines of table 4 for the link IDs decoded here: block length, the two sizes and the eight
   primes of the interleaver, the pattern and the tail pattern. Table 4 also has a line for the
   8-PSK and 16-QAM link IDs and for link ID 14 (896 bits, with tail pattern 6, which sends 12 bits):
   those are not decoded. */
static const struct code {
    int id;                 /* link ID */
    int k;                  /* bits in */
    int k1, k2, p[8];       /* the interleaver: its two sizes and its primes */
    const char *sent, *tail;
} CODES[] = {
    { 5,  288, 2, 144, { 47,  17, 233, 127, 239, 139, 199, 163}, PATTERN_8, TAIL_8B},
    { 6,  672, 2, 336, { 37, 101, 191, 149,  79, 131, 229,  31}, PATTERN_8, TAIL_8B},
    { 7, 1056, 4, 264, { 23,  31, 167, 223,  59, 113,  47, 211}, PATTERN_8, TAIL_8B},
    {11,  432, 2, 216, {127, 191, 241,   5,  83, 109, 107, 179}, PATTERN_6, TAIL_6A},
    {17, 1872, 6, 312, {211,  61, 227, 239, 181,  79,  73, 193}, PATTERN_6, TAIL_6A},
};

/* The code with 8 states that the turbo code uses twice (A2-1.2.4.2, figure 8). With D a delay of
   one bit: what goes into the three delays is the bit plus the delays 2 and 3 (1 + D2 + D3), the
   first check bit taps 1 + D + D3 and the second 1 + D + D2 + D3. */
static int NEXT[8][2];          /* state after input x */
static float CHECK[8][2][2];    /* the two check bits that come with it, as +1 for 0 and -1 for 1 */

static void trellis(void) {
    for (int s = 0; s < 8; s++)
        for (int x = 0; x < 2; x++) {
            int s1 = s >> 2, s2 = s >> 1 & 1, s3 = s & 1, a = x ^ s2 ^ s3;
            NEXT[s][x] = a << 2 | s1 << 1 | s2;
            CHECK[s][x][0] = 1 - 2 * (a ^ s1 ^ s3);
            CHECK[s][x][1] = 1 - 2 * (a ^ s1 ^ s2 ^ s3);
        }
}

/* One of the two codes. In: how sure each bit and its two check bits look (above 0 means 0).
   Out: how sure each bit looks given all the others. Only the best path counts (max-log):
   once through the bits forwards, once backwards. */
static void bcjr(const float *lx, const float *l0, const float *l1, int n, float *out) {
    const float NEVER = -1e9f;
    static float forward[MAX_BITS + 4][8];
    float backward[8] = {0, NEVER, NEVER, NEVER, NEVER, NEVER, NEVER, NEVER};

    for (int s = 0; s < 8; s++) forward[0][s] = s ? NEVER : 0;
    for (int i = 0; i < n; i++) {
        float q[8] = {NEVER, NEVER, NEVER, NEVER, NEVER, NEVER, NEVER, NEVER}, top = NEVER;
        for (int s = 0; s < 8; s++)
            for (int x = 0; x < 2; x++) {
                float v = forward[i][s] + .5f * (lx[i] * (1 - 2 * x) + l0[i] * CHECK[s][x][0] + l1[i] * CHECK[s][x][1]);
                if (v > q[NEXT[s][x]]) q[NEXT[s][x]] = v;
            }
        for (int s = 0; s < 8; s++)
            if (q[s] > top) top = q[s];
        for (int s = 0; s < 8; s++) forward[i + 1][s] = q[s] - top;
    }

    for (int i = n - 1; i >= 0; i--) {
        float q[8], best[2] = {NEVER, NEVER}, top = NEVER;      /* best[x]: the best path on which this bit is x */
        for (int s = 0; s < 8; s++) {
            q[s] = NEVER;
            for (int x = 0; x < 2; x++) {
                float v = .5f * (lx[i] * (1 - 2 * x) + l0[i] * CHECK[s][x][0] + l1[i] * CHECK[s][x][1]) + backward[NEXT[s][x]];
                if (v > q[s]) q[s] = v;
                if (forward[i][s] + v > best[x]) best[x] = forward[i][s] + v;
            }
            if (q[s] > top) top = q[s];
        }
        out[i] = best[0] - best[1];
        for (int s = 0; s < 8; s++) backward[s] = q[s] - top;
    }
}

/* CRC-32 over bits; 0 when the bits end in their own CRC. A2-1.2.5: the polynomial below, the
   register starts as all ones, highest bit first, and the CRC is sent as it stands, so that data
   and CRC together leave nothing. */
static uint32_t crc32(const unsigned char *bits, int n) {
    uint32_t r = 0xFFFFFFFFu;
    for (int i = 0; i < n; i++) {
        uint32_t top = (r >> 31) ^ bits[i];
        r <<= 1;
        if (top) r ^= 0x04C11DB7u;
    }
    return r;
}

/* Soft received bits (above 0 means 0) to message bits u. Returns the round in which the CRC came
   out right, 0 if it never did. */
static int turbo(const float *soft, const struct code *code, unsigned char *u) {
    static float got[MAX_BITS + 6][6];      /* what was received of each encoder output, 0 where nothing was sent */
    static float x1[MAX_BITS + 3], y1[MAX_BITS + 3], y2[MAX_BITS + 3];      /* first code: the bits and its checks */
    static float x2[MAX_BITS + 3], z1[MAX_BITS + 3], z2[MAX_BITS + 3];      /* second code: the bits shuffled */
    static float in[MAX_BITS + 3], out[MAX_BITS + 3], hint[MAX_BITS], hint1[MAX_BITS];
    static int shuffle[MAX_BITS];
    int k = code->k, n = k + 3, rows = (int)strlen(code->sent) / 6;

    for (int i = 0, j = 0; i < k + 6; i++)
        for (int col = 0; col < 6; col++) {
            char sent = i < k ? code->sent[6 * (i % rows) + col] : code->tail[6 * (i - k) + col];
            got[i][col] = sent == '1' ? soft[j++] : 0;
        }

    /* the order in which the second code sees the bits: the formulas of A2-1.2.4.3, which count
       from 1 where this counts from 0 */
    for (int s = 0; s < k; s++) {
        int m = s % 2, i = s / (2 * code->k2), j = s / 2 - i * code->k2;
        int t = (19 * i + 1) % (code->k1 / 2), q = (code->p[t % 8] * j + 21 * m) % code->k2;
        shuffle[s] = 2 * (t + q * (code->k1 / 2) + 1) - m - 1;
    }

    for (int i = 0; i < n; i++) {
        int r = i < k ? i : i + 3;      /* the three tail bits of the second code come behind those of the first */
        x1[i] = got[i][0];
        y1[i] = got[i][1];
        y2[i] = got[i][2];
        x2[i] = i < k ? got[shuffle[i]][0] : got[r][3];
        z1[i] = got[r][4];
        z2[i] = got[r][5];
    }

    /* the two codes in turn, each passing on what it learned about the bits, a little toned down */
    memset(hint, 0, sizeof hint);
    for (int round = 1; round <= 10; round++) {
        for (int i = 0; i < n; i++) in[i] = x1[i] + (i < k ? hint[i] : 0);
        bcjr(in, y1, y2, n, out);
        for (int i = 0; i < k; i++) hint1[i] = .75f * (out[i] - in[i]);

        for (int i = 0; i < n; i++) in[i] = x2[i] + (i < k ? hint1[shuffle[i]] : 0);
        bcjr(in, z1, z2, n, out);
        for (int i = 0; i < k; i++) {
            hint[shuffle[i]] = .75f * (out[i] - in[i]);
            u[shuffle[i]] = out[i] < 0;
        }
        if (!crc32(u, k)) return round;
    }
    return 0;
}

/* ================================================================================================
   VDES decoder: what a decoded burst holds
   ================================================================================================ */

/* the VDE-TER messages of table 35 */
static const char *TYPES[] = {"0 media access control", "4 resource allocation", "13 ACK/NACK",
                              "20 bulletin board, start", "21 bulletin board, middle", "22 bulletin board, end",
                              "74 data, start", "75 data, middle", "76 data, end", "90 resource request",
                              "92 short data, with ACK", "93 short data, no ACK"};

/* six bits of the bytes d, from bit `from` on, as a character of a sentence the way VDM does it;
   past the last byte the bits are 0 */
static char six(const unsigned char *d, int n, int from) {
    int v = 0;
    for (int b = from; b < from + 6; b++) v = v << 1 | (b < 8 * n ? d[b / 8] >> (7 - b % 8) & 1 : 0);
    return v + (v < 40 ? 48 : 56);
}

/* The data of one segment as a sentence: EDM of IALA guideline G1139 (edition 3, C 8.1), talker VE.
   A number of our own from 0 to 999, the sender, the destination (empty: everyone), the data six
   bits to a character, fill bits. One sentence however long the data is: EDM has no fragments.
   M.2092 leaves the sentences to "the applicable international standards" (A4-7) and none is
   public; the guideline calls its own "provisional" and IALA has withdrawn it since. */
static void vde_nmea(const unsigned char *d, int n, unsigned from, unsigned to) {
    static int number;
    static char s[64 + MAX_BITS / 6];
    int len = snprintf(s, sizeof s, "$VEEDM,%d,%09u,", number, from), sum = 0;

    if (to) len += snprintf(s + len, sizeof s - len, "%09u", to);
    s[len++] = ',';
    for (int at = 0; at < 8 * n; at += 6) s[len++] = six(d, n, at);
    len += snprintf(s + len, sizeof s - len, ",%d", (6 - 8 * n % 6) % 6);

    for (int i = 1; i < len; i++) sum ^= s[i];
    printf("  nmea:   %s*%02X\n", s, sum);
    number = (number + 1) % 1000;
}

/* The data of a segment, as far as it is laid out by IALA recommendation R1027 (edition 1.1), which is
   not part of M.2092: a payload format identifier (1 byte) and, for identifier 0, a message format
   (1 byte, table 4). Taken apart is the one format received off the air so far:

       table 10, VDE-TER status report:  identifier 0, format 5, MMSI of the bulletin board in use
                 (4 bytes; 0: the default one), its priority (1) and version (2), capability (1),
                 VDE-TER receivers (1), VDE-SAT receivers (1), link IDs supported (4 bytes, a bit each)

   Of the other formats of table 4 the name is printed; of anything else, nothing. */
static const char *FORMATS[] = {"0 certificate request", "1 certificate report", "2 encapsulated AIS message",
                                "3 UTF8 text message", "4 application acknowledgement", "5 VDE-TER status report",
                                "6 encapsulated ASM message", "7 VDE AtoN report"};
static const int STATUS_IDS[] = {12, 13, 14, 15, 16, 18, 23, 27, 28, 29, 35, 36, 37, 38, 41, 42, 48};   /* bit 0 up */

static void content(const unsigned char *d, int n) {
    if (n < 2 || d[0] || d[1] > 7) return;
    printf("  content: %s", NAMED(FORMATS, d[1]));
    if (d[1] != 5 || n != 16) {
        printf(", not taken apart\n");
        return;
    }
    unsigned board = (unsigned)d[2] << 24 | d[3] << 16 | d[4] << 8 | d[5];
    unsigned ids = (unsigned)d[12] << 24 | d[13] << 16 | d[14] << 8 | d[15];
    if (board) printf(": bulletin board of %09u", board);
    else printf(": default bulletin board");
    printf(", priority %d, version %d, capability %d, VDE-TER receivers %d, VDE-SAT receivers %d, link IDs", d[6],
           d[7] << 8 | d[8], d[9], d[10], d[11]);
    for (int bit = 0; bit < 17; bit++)
        if (ids >> bit & 1) printf(" %d", STATUS_IDS[bit]);
    printf("\n");
}

/* The payload of a data message (A4-4.29): segments one behind the other, each a header and data.

       table 54, unsigned:  type 0 (2 bits), sequential ID (14 bits), bytes of data (2 bytes), data
       table 55, signed:    type 1, sequential ID, format (7 bits), a bit that says whether a
                            "valid until" time (4 bytes) follows, certificate fingerprint (6 bytes),
                            signature (64 bytes), bytes of data (2 bytes), data

   The data of each segment goes out as a sentence, after what content can tell of it. A signature is
   not checked. */
static void segments(const unsigned char *d, int n, unsigned from, unsigned to) {
    for (int pos = 0; pos < n;) {
        int type = d[pos] >> 6;
        int head = type == 0 ? 4 : type == 1 && pos + 3 <= n ? 75 + 4 * (d[pos + 2] & 1) : 0;
        int size = head && pos + head <= n ? d[pos + head - 2] << 8 | d[pos + head - 1] : -1;

        if (size < 0 || pos + head + size > n) {    /* no header as in the tables: no telling what is data */
            printf("  segment: %d bytes not taken apart, no sentence\n", n - pos);
            return;
        }
        printf("  segment: %s, sequential ID %d, %d bytes of data\n", type ? "signed (not checked)" : "unsigned",
               (d[pos] & 63) << 8 | d[pos + 1], size);
        content(d + pos + head, size);
        if (size) vde_nmea(d + pos + head, size, from, to);
        pos += head + size;
    }
}

/* The bytes of a decoded burst.

   VDE-TER (A4-4.6, figure 24): messages one behind the other and padding to fill the burst, the
   padding being a message of one byte, 81 (A4-4.9.13). Every other message starts with its type
   (1 byte) and its length in bytes, itself included (2 bytes, the high one first: A4-4.5), so the
   messages can be walked without knowing them. Taken apart here are the two short data messages:

       table 40, type 92:  type, length, source (4 bytes), session (1), destination (4),
                           retransmission number (1; 255: no ACK asked), payload
       table 41, type 93:  type, length, source (4), session (1), destination (4; 0: everyone), payload

   Their payload is taken apart further by segments, above.

   Of the others (tables 36 to 51) the content is printed as it is. M.2092-2 changed one of them:
   type 0 is now 12 bytes with the sender in it, where M.2092-1 had 8.

   ASM (A3-7): no bytes but fields of bits, the first four being a message ID from 0 to 7
   (table 25). Printed as it is. */
static void messages(const unsigned char *d, int n, int vde) {
    int pos = 0;
    while (vde && pos < n) {
        int type = d[pos], pad = 0;
        int len = pos + 3 <= n ? d[pos + 1] << 8 | d[pos + 2] : 0;
        const char *name = NAMED(TYPES, type);

        while (pos + pad < n && d[pos + pad] == 81) pad++;
        if (pad) {
            printf("  message: %d padding bytes\n", pad);
            pos += pad;
            continue;
        }
        if (!strcmp(name, "unknown") || len < 3 || pos + len > n) {     /* no telling where the next one starts */
            printf("  message: type %d (%s), not taken apart:", type, name);
            break;
        }

        int head = 3;       /* bytes in front of the content */
        unsigned from = 0, to = 0;
        printf("  message: type %d (%s), %d bytes", type, name, len);
        if ((type == 92 && len >= 13) || (type == 93 && len >= 12)) {
            from = (unsigned)d[pos + 3] << 24 | d[pos + 4] << 16 | d[pos + 5] << 8 | d[pos + 6];
            to = (unsigned)d[pos + 8] << 24 | d[pos + 9] << 16 | d[pos + 10] << 8 | d[pos + 11];
            printf(", from %09u to %09u%s", from, to, to ? "" : type == 93 ? " (everyone)" : " (INVALID: it needs a destination, no sentence)");
            if (d[pos + 7]) printf(", session %d", d[pos + 7]);     /* kept for later use, 0 so far */
            head = 12;
            if (type == 92) {       /* a count behind the destination; 255 stands for: no ACK wanted */
                if (d[pos + 12] == 255) printf(", no ACK asked this time");
                else printf(", ACK asked, retransmission %d", d[pos + 12]);
                head = 13;
            }
        }
        printf(", %s ", head > 3 ? "payload" : "content");
        for (int i = pos + head; i < pos + len; i++) printf("%02x", d[i]);
        printf("\n");
        if (head > 3 && (to || type == 93)) segments(d + pos + head, len - head, from, to);     /* only type 93 may go to everyone */
        pos += len;
    }

    if (pos < n) {      /* what was not taken apart, the first 48 bytes of it */
        if (!vde) printf("  message:");
        for (int i = pos; i < n && i < pos + 48; i++) printf(" %02x", d[i]);
        printf(n > pos + 48 ? " ...\n" : "\n");
    }
}

/* An ASM burst as it was decoded, without the CRC, in sentences laid out like VDM: fragments,
   fragment, sequence number, channel, link ID, the bits six to a character, fill bits. !AIASM is
   a name of our own: the layout of the official sentence (ADM, IEC PAS 63343) is not public. The
   channel of ASM 1 and ASM 2 is written as 2027 and 2028, their numbers in figure 2. */
static void asm_nmea(const unsigned char *d, int n, const channel *c, int id) {
    static int sequence;
    const int per = 54;         /* characters a sentence: keeps it within the 82 of NMEA */
    int chars = (8 * n + 5) / 6, parts = (chars + per - 1) / per;

    for (int f = 0, at = 0; f < parts; f++) {
        char s[128];
        int len = snprintf(s, sizeof s, "!AIASM,%d,%d,", parts, f + 1), sum = 0;
        if (parts > 1) len += snprintf(s + len, sizeof s - len, "%d", sequence);
        len += snprintf(s + len, sizeof s - len, ",%s,%d,", c->name[4] == '1' ? "2027" : "2028", id);

        for (int k = 0; k < per && at < chars; k++, at++) s[len++] = six(d, n, 6 * at);
        len += snprintf(s + len, sizeof s - len, ",%d", f + 1 == parts ? 6 * chars - 8 * n : 0);

        for (int i = 1; i < len; i++) sum ^= s[i];
        printf("  nmea:   %s*%02X\n", s, sum);
    }
    if (parts > 1) sequence = (sequence + 1) % 10;
}

/* ================================================================================================
   VDES decoder: from the filtered samples of a burst to its bits
   ================================================================================================ */

/* The standard says nothing on how to receive, only how good a receiver has to be (the dB of
   tables 7 and 8). What it does fix here: the scrambler, and which bit of a symbol is which. */

static unsigned char SCRAMBLE[2 * MAX_SYMBOLS];     /* the bits the sender added to the data */

/* A2-1.2.6, figure 9: a register of 15 bits that starts as 100101010000000 at every burst; its
   last two bits are added up, and that sum is both the next scrambling bit and the bit that
   enters the register. */
static void scrambler(void) {
    int r[15] = {1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0};
    for (int i = 0; i < 2 * MAX_SYMBOLS; i++) {
        int b = r[13] ^ r[14];
        SCRAMBLE[i] = b;
        memmove(r + 1, r, 14 * sizeof *r);
        r[0] = b;
    }
}

/* spectrum of n points, n a power of two, in place */
static void fft(double complex *a, int n) {
    for (int i = 1, j = 0; i < n; i++) {        /* the points in the order the steps below need */
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double complex t = a[i];
            a[i] = a[j];
            a[j] = t;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {    /* spectra of 2, 4, 8 ... points, each from two of half the size */
        double complex step = cexp(-2 * PI * I / len);
        for (int i = 0; i < n; i += len) {
            double complex w = 1;
            for (int k = 0; k < len / 2; k++, w *= step) {
                double complex u = a[i + k], v = a[i + k + len / 2] * w;
                a[i + k] = u + v;
                a[i + k + len / 2] = u - v;
            }
        }
    }
}

/* The carrier of a burst in cycles a symbol, from all of its symbols. Their fourth power takes the
   data off and leaves a tone at four times the carrier: the highest line of its spectrum. That
   cannot tell carriers a quarter of the symbol rate apart; the known symbols can. */
static double burst_carrier(const cf *z, const cf *known, int n, int rate) {
    static double complex line[4096];
    double wide = 1.1 * SEARCH_HZ / rate, edge = 4 * wide < .5 ? 4 * wide : .5;

    int size = 4;
    while (size < 2 * n) size *= 2;         /* twice the points: lines half a step apart */
    memset(line, 0, sizeof line);
    for (int i = 0; i < n; i++) {
        float size2 = power(z[i]);
        cf w = z[i] * z[i];
        if (size2 > 0) line[i] = -w * w / size2;
    }
    fft(line, size);

    double step = 1. / size, top = -1;
    int at = 0;
    for (int k = -size / 2; k < size / 2; k++) {
        double a = cabs(line[k & (size - 1)]);
        if (fabs(k * step) <= edge && a > top) {
            top = a;
            at = k;
        }
    }
    double lo = cabs(line[(at - 1) & (size - 1)]), hi = cabs(line[(at + 1) & (size - 1)]);      /* the top lies between two lines */
    double turn = (at * step + (lo < top && hi < top ? step * .5 * (lo - hi) / (lo - 2 * top + hi) : 0)) / 4;

    double best = -1;
    int quarter = 0;
    for (int m = -2; m <= 2; m++) {
        cf a = 0;
        if (fabs(turn + m / 4.) > wide) continue;
        for (int i = 0; i < KNOWN_SYMBOLS; i++) a += z[i] * conjf(known[i]) * cexp(-2 * PI * I * (turn + m / 4.) * i);
        if (cabsf(a) > best) {
            best = cabsf(a);
            quarter = m;
        }
    }
    return turn + quarter / 4.;
}

/* Takes the carrier off the symbols and turns them upright. The phase starts on the known symbols
   and then follows the decisions made on the data, four ways. Returns the size of the symbols and
   of the noise on them, each along one axis. Their ratio is the "dB per symbol" that is printed:
   Es/N0, the figure of tables 7 and 8 and the SINR of A2-1.2.8. The standard suggests measuring it
   from how far the symbols lie from their decided places; this does it without decisions. */
static void follow_phase(cf *z, const cf *known, int n, double turn, float *amp, float *noise) {
    cf phase = 0;
    double p2 = 0, p4 = 0;      /* the power of the data symbols and its square, averaged */

    for (int i = 0; i < n; i++) z[i] *= cexp(-2 * PI * I * turn * i);
    for (int i = 0; i < KNOWN_SYMBOLS; i++) phase += z[i] * conjf(known[i]) / KNOWN_SYMBOLS;

    for (int i = 0; i < n; i++) {
        cf v = z[i] * conjf(phase) / (cabsf(phase) + 1e-30f);
        cf decided = ((crealf(v) > 0 ? 1 : -1) + I * (cimagf(v) > 0 ? 1 : -1)) * (float)sqrt(.5);
        if (i < KNOWN_SYMBOLS) decided = known[i];

        phase = .99f * phase + .01f * z[i] * conjf(decided);
        z[i] = z[i] * conjf(phase) / (cabsf(phase) + 1e-30f);
        if (i >= KNOWN_SYMBOLS) {
            double p = power(z[i]);
            p2 += p / (n - KNOWN_SYMBOLS);
            p4 += p * p / (n - KNOWN_SYMBOLS);
        }
    }

    /* Signal and noise from those two averages: with signal S and noise N, the power is S + N on
       average and its square S*S + 4*S*N + 2*N*N. That needs no decisions, so it also holds where
       many of them are wrong. Kept between 40 dB and -10 dB. */
    double signal = sqrt(fmax(2 * p2 * p2 - p4, 0));
    signal = fmin(fmax(signal, .09 * p2), .9999 * p2);
    *amp = sqrt(signal / 2);
    *noise = (p2 - signal) / 2;
}

/* decodes the burst under way; 1 if the CRC came out right */
static int decode(channel *c, const struct code *code) {
    static cf z[MAX_SYMBOLS], known[KNOWN_SYMBOLS];
    static float soft[2 * MAX_SYMBOLS];
    static unsigned char bit[MAX_BITS], bytes[MAX_BITS / 8];
    const cf eighth = cexpf(I * (float)PI / 4);
    int n = KNOWN_SYMBOLS + LINKS[c->hit.link].data;
    float amp, noise;

    /* the symbols, every other one turned back an eighth so that all sit on the same four points */
    for (int i = 0; i < n; i++) {
        z[i] = between(c, c->hit.t + SPS * i) * (i & 1 ? eighth : 1);
        if (i < SYNC_SYMBOLS) known[i] = HEAD[i] * (i & 1 ? eighth : 1);
        else if (i < KNOWN_SYMBOLS) known[i] = WORD[c->hit.id][i - SYNC_SYMBOLS] * (i & 1 ? eighth : 1);
    }

    double turn = burst_carrier(z, known, n, c->rate);
    follow_phase(z, known, n, turn, &amp, &noise);

    /* each data symbol carries two bits, the first on I and the second on Q (figure 11); the
       scrambler's bits go on in the same order (A2-1.2.9). How sure each looks, scrambling taken off: */
    for (int i = KNOWN_SYMBOLS, j = 0; i < n; i++, j += 2) {
        soft[j] = crealf(z[i]) * -2 * amp / (noise + 1e-12f) * (1 - 2 * SCRAMBLE[j]);
        soft[j + 1] = cimagf(z[i]) * -2 * amp / (noise + 1e-12f) * (1 - 2 * SCRAMBLE[j + 1]);
    }

    int right = turbo(soft, code, bit);
    printf("  data:   carrier %+.1f Hz from the whole burst, %.1f dB per symbol, checksum %s\n", turn * c->rate,
           10 * log10(amp * amp / (noise + 1e-12)), right ? "right" : "WRONG");
    if (!right) return 0;

    int count = (code->k - 32) / 8;     /* bytes, without the CRC; the highest bit of a byte comes first (A2-1.2.4.1) */
    for (int i = 0; i < count; i++) {
        bytes[i] = 0;
        for (int b = 0; b < 8; b++) bytes[i] = bytes[i] << 1 | bit[8 * i + b];
    }
    int vde = c->rate > 9600;
    if (!vde) asm_nmea(bytes, count, c, code->id);
    messages(bytes, count, vde);
    return 1;
}

/* ================================================================================================
   VDES detector

   A2-1.2.3.2 gives the sync word (table 1) and says what it is for: the double Barker sequence
   "allows for detection of the two correlation peaks", and "the correlation peak size indicates
   frequency offset". How to detect is left open. Here the two Barker codes are matched one by one
   and their sizes added, at a row of carrier offsets; a peak counts as a burst only if one of the
   link ID words of this channel follows it. Any two of the 64 words (table 3) differ in 16 of
   their 32 bits, or in all 32, so the word that fits best is the link ID.
   ================================================================================================ */

/* The 43 known symbols of a burst against the sync word with a link ID word behind it, at a
   carrier of `turn` cycles a symbol. Tries all 64 words, or only word `only`; the best is in *id. */
static float match(const cf *v, float energy, double turn, int only, int *id) {
    cf head = 0, w[LINK_SYMBOLS];
    float best = -1;
    for (int n = 0; n < KNOWN_SYMBOLS; n++) {
        cf r = v[n] * cexp(-2 * PI * I * turn * n);
        if (n < SYNC_SYMBOLS) head += r * conjf(HEAD[n]);
        else w[n - SYNC_SYMBOLS] = r;
    }
    for (int word = only < 0 ? 0 : only; word < (only < 0 ? 64 : only + 1); word++) {
        cf a = head;
        for (int n = 0; n < LINK_SYMBOLS; n++) a += w[n] * conjf(WORD[word][n]);
        float s = power(a) / (KNOWN_SYMBOLS * energy + 1e-30f);
        if (s > best) {
            best = s;
            *id = word;
        }
    }
    return best;
}

/* The 16 link ID symbols on their own, in the phase the sync word sets. A sync word with nothing
   behind it, or with something else, scores low here. */
static float alone(const cf *v, double turn, int id) {
    cf head = 0, word = 0;
    float energy = 0;
    for (int n = 0; n < KNOWN_SYMBOLS; n++) {
        cf r = v[n] * cexp(-2 * PI * I * turn * n);
        if (n < SYNC_SYMBOLS) head += r * conjf(HEAD[n]);
        else {
            word += r * conjf(WORD[id][n - SYNC_SYMBOLS]);
            energy += power(r);
        }
    }
    float p = crealf(word * conjf(head)) / (cabsf(head) + 1e-30f);
    return p > 0 ? p * p / (LINK_SYMBOLS * energy + 1e-30f) : 0;
}

/* the burst under way is all in: say what it is, and decode it if we can */
static void report(channel *c) {
    int link = c->hit.link, id = c->hit.id;
    double when = seconds(c, c->hit.t);     /* first symbol of the sync word */

    printf("burst at %.4f s on channel %s (%.4f MHz)\n", when, c->name, c->hz / 1e6);
    printf("  found:  sync %.2f, link ID %d score %.2f (alone %.2f), carrier %+.0f Hz, level %.1f dB\n", c->hit.sync, id,
           c->hit.score, c->hit.alone, c->hit.hz, 10 * log10(c->hit.energy / KNOWN_SYMBOLS + 1e-30));
    printf("  format: %s, bandwidth %d kHz, modulation %s, %d symbols/s, roll-off %.2f", LINKS[link].kind, c->khz,
           LINKS[link].modulation, c->rate, c->roll);
    if (LINKS[link].out) printf(", needs %.1f dB by the standard", LINKS[link].needs);
    printf("\n  decode: %d symbols from %.4f s", LINKS[link].data, when + (double)KNOWN_SYMBOLS / c->rate);
    if (!LINKS[link].out) printf(": the standard gives them no data format\n");
    else {
        printf(" -> %s, %d bits each = %d bits -> descramble -> ", LINKS[link].modulation, LINKS[link].per,
               LINKS[link].data * LINKS[link].per);
        if (LINKS[link].turbo) printf("turbo %s -> ", LINKS[link].turbo);
        else printf("no error correction, ");
        printf("%d bits = %d data + 32 CRC\n", LINKS[link].out, LINKS[link].out - 32);
    }

    c->hit.on = 0;
    if (folder) {
        char what[16];
        snprintf(what, sizeof what, "link%d", id);
        save(c, what, when, (double)(KNOWN_SYMBOLS + LINKS[link].data) / c->rate);
    }
    if (!LINKS[link].out) {
        printf("  data:   nothing to decode\n");
        return;
    }
    if (c->hit.stop - (1 + FILTER_SPAN) * SPS > c->ended) {     /* its last symbol lies past the last sample of the input */
        printf("  data:   cut off by the end of the file\n");
        return;
    }
    for (unsigned i = 0; i < sizeof CODES / sizeof *CODES; i++)
        if (CODES[i].id == id) {
            c->good += decode(c, &CODES[i]);
            return;
        }
    printf("  data:   not decoded: only link ID 5, 6, 7, 11 and 17 are\n");
}

/* A peak of the sync word detector at filtered sample `at`: is there a link ID behind it? */
static void candidate(channel *c, long long at) {
    const int M = RING - 1;

    /* the top of the peak lies between samples: that is where the burst starts */
    float a = c->sync[(at - 1) & M], b = c->sync[at & M], d = c->sync[(at + 1) & M];
    double t = at + fmax(-.5, fmin(.5, .5 * (a - d) / (a - 2 * b + d - 1e-30)));

    cf v[KNOWN_SYMBOLS];
    float energy = 0;
    for (int n = 0; n < KNOWN_SYMBOLS; n++) {
        v[n] = between(c, t + SPS * n);
        energy += power(v[n]);
    }

    /* the best link ID word and carrier. The detector may have picked the carrier offset next to
       the right one, so one offset to each side is searched, in fine steps */
    double fine = .006 * c->rate, mid = (c->bin[at & M] - c->bins / 2) * c->spacing, hz = 0;
    float score = -1;
    int id = 0, any;
    for (double f = mid - c->spacing; f < mid + c->spacing + fine; f += fine) {
        float s = match(v, energy, f / c->rate, -1, &any);
        if (s > score) {
            score = s;
            id = any;
            hz = f;
        }
    }

    int link = -1;
    for (int i = 0; i < LINK_COUNT; i++)
        if (LINKS[i].id == id && LINKS[i].rate == c->rate) link = i;
    if (link < 0) return;       /* a word this channel cannot carry */

    /* the carrier between two fine steps */
    float lo = match(v, energy, (hz - fine) / c->rate, id, &any), hi = match(v, energy, (hz + fine) / c->rate, id, &any);
    if (lo < score && hi < score) {
        hz += fine * .5 * (lo - hi) / (lo - 2 * score + hi);
        score = match(v, energy, hz / c->rate, id, &any);
    }

    if (score < LINK_LINE + (LINKS[link].needs > 3 ? LINK_LINE_STRONG : 0)) return;
    float own = alone(v, hz / c->rate, id);
    if (own < ALONE_LINE) return;

    if (c->hit.on) report(c);
    c->hit.on = 1;
    c->hit.link = link;
    c->hit.id = id;
    c->hit.t = t;
    c->hit.hz = hz;
    c->hit.sync = b;
    c->hit.score = score;
    c->hit.alone = own;
    c->hit.energy = energy;
    c->hit.stop = at + (KNOWN_SYMBOLS + LINKS[link].data) * SPS;
    c->hit.report = c->hit.stop + c->rate * SPS / 1000;     /* 1 ms after its last symbol */
    c->found++;
}

/* One more filtered sample of a VDES channel. */
static void detect(channel *c, cf v) {
    const int M = RING - 1;
    long long n = c->made;
    c->y[n & M] = v;
    if (c->hit.on && n >= c->hit.report) report(c);

    /* score of a sync word whose last symbol is this sample */
    long long start = n - (SYNC_SYMBOLS - 1) * SPS;
    if (start < 0) return;

    float energy = 0, best = 0;
    int bin = 0;
    for (int k = 1; k < SYNC_SYMBOLS; k++) energy += power(c->y[(start + k * SPS) & M]);
    for (int b = 0; b < c->bins; b++) {
        cf first = 0, second = 0;       /* the two Barker codes; the lone 1 in front is left out */
        for (int k = 1; k < 14; k++) first += c->ref[b][k] * c->y[(start + k * SPS) & M];
        for (int k = 14; k < SYNC_SYMBOLS; k++) second += c->ref[b][k] * c->y[(start + k * SPS) & M];
        float s = power(first) + power(second);
        if (s > best) {
            best = s;
            bin = b;
        }
    }
    c->sync[start & M] = best / (13 * energy + 1e-30f);
    c->bin[start & M] = bin;

    /* a sync word is judged once the 43 known symbols behind it are in: is it the top of a peak,
       and not inside the burst found before? */
    long long at = n - (KNOWN_SYMBOLS + 1) * SPS;
    if (at < 0 || at < c->hit.stop || c->sync[at & M] < SYNC_LINE) return;
    for (int j = 1; j <= 2 * SPS; j++)
        if (c->sync[(at - j) & M] > c->sync[at & M] || c->sync[(at + j) & M] >= c->sync[at & M]) return;
    candidate(c, at);
}

/* ================================================================================================
   VDE-SAT, satellite to ship: found, not decoded

   A satellite sends bursts of 0.39 s (15 slots) or 2.39 s (90 slots): tables 10 and 11. They
   carry no link ID word; the format of a burst is agreed beforehand over the bulletin board,
   which itself always comes in link ID 32 (A5-3.5.1). What a burst does show is its sync word,
   one of the two that table 1 gives for satellites, and that word comes back at a fixed distance
   all through the burst (A5-2.10). The distance tells the formats apart.

   The carrier of a satellite is up to 4 kHz off and drifts, as the satellite moves at about 8 km/s (A5-2.1.2).
   So a word is not matched as a whole. It is cut into pieces of one symbol, or of two chips
   where the bits are spread; each piece is matched to what was sent and compared with the piece
   before it. A carrier offset turns every piece against its neighbour by the same angle, so the
   comparisons add up whatever the offset is, and the angle of their sum is the offset. Table 1
   notes of these words: "best autocorrelation for differential detection".

   A first word that fits well enough starts a burst on trial, once for every format that word
   may belong to. The words that should follow are then looked for where that format puts them,
   and the burst counts only if they are there: they are judged without the first one. The same
   carrier offset stretches or shrinks the time between words (a satellite coming closer sends,
   as seen from here, faster), and that is allowed for.

   The carrier offset is printed, and used to place the next sync word. Nothing is corrected with
   it, as nothing is decoded.

   All of this part but the tables is this program's own. It was tried on bursts made from those
   same tables and on nothing else: none of it has met a real signal.
   ================================================================================================ */

enum { GOLD, WORD_27, WORD_48, SHORT, SAT_KINDS };

/* The sync words as a detector meets them.
     GOLD     the 48 bits, each spread over 8 chips with one of two Gold codes of 2047 chips, which
              run on from the first chip of the burst (A5-2.5.2, table 62): link ID 25 and 32
     WORD_27  the 27 symbols in pi/4-QPSK, a 1 sent as 11 and a 0 as 00, as on land
     WORD_48  the 48 bits in BPSK
     SHORT    the 48 bits, each spread over 2 chips with 0010 (A5-2.5.2): link ID 28 and 29 */
static const struct {
    const char *name;
    int chips;              /* length of the word */
    int piece;              /* chips matched as one */
    int codes;              /* spreading codes it may come in */
    float first, rest;      /* score, from 0 to 1, that a first word needs, and the ones behind it together:
                               3 to 4 times what noise scores on a first word (1 over the root of its
                               comparisons), and somewhat over half of that for the rest */
} SAT_SYNC[SAT_KINDS] = {
    {"48 bits spread 8 times with a Gold code", 384, 2, 2, .30f, .20f},
    {"27 symbols in pi/4-QPSK",                  27, 1, 1, .60f, .40f},
    {"48 bits in BPSK",                          48, 1, 1, .50f, .30f},
    {"48 bits spread twice",                     96, 2, 1, .50f, .25f},
};

/* The formats a satellite may send in: tables 10 and 11, row by row:
     rate    "CDMA chip rate", or "Symbol rate" where nothing is spread
     words   "Number of syncwords"
     apart   "Syncword distance", in chips
     chips   "Symbols/burst", in chips
   Two link IDs share a line where their sync words are the same and only the data differs. */
static const struct {
    const char *id;
    int rate, kind, words, apart, chips;
    const char *sent;
} SATS[] = {
    {"32",        33600, GOLD,     4,  531 * 8,   1645 * 8, "BPSK spread 8 times, 4200 symbols/s, turbo 1/4: bulletin board and announcements"},
    {"25",        33600, GOLD,    10, 1004 * 8,  10046 * 8, "BPSK spread 8 times, 4200 symbols/s, turbo 1/2"},
    {"26 or 27",  33600, WORD_27, 35, 2268,      80371,     "pi/4-QPSK with turbo 1/4 (26) or 8-PSK with turbo 1/2 (27), 33600 symbols/s"},
    {"34",        33600, WORD_27,  6, 2619,      13150,     "pi/4-QPSK, 33600 symbols/s, turbo 1/3"},
    {"33",        33600, WORD_48,  6, 2619,      13171,     "BPSK, 33600 symbols/s, turbo 1/3"},
    {"28 or 41",  72000, SHORT,   32, 2690 * 2,  86112 * 2, "BPSK spread twice, 36000 symbols/s"},
    {"29 or 42", 112800, SHORT,   32, 4214 * 2, 134908 * 2, "BPSK spread twice, 56400 symbols/s"},
};
#define SAT_COUNT ((int)(sizeof SATS / sizeof *SATS))

#define SAT_STEP 2          /* a first word is looked for at every second filtered sample */
#define SAT_ROW 1024        /* chips kept of a satellite channel: more than the longest sync word */
#define SAT_LONGEST 384     /* that word, in chips */
#define SAT_TRIALS 64       /* bursts on trial at one time, per channel */
#define SAT_EARLY 3         /* a trial that shows nothing in this many words behind the first is given up */
#define SAT_THERE .5f       /* a Gold code needs its sync word under it: 1 is there, 0 is not (see sat_word_there) */

typedef struct {
    int on;
    int format, code;       /* row of SATS, and which Gold code */
    double t;               /* filtered sample of its first chip */
    int words;              /* sync words looked at so far */
    cf turn, rest;          /* the comparisons added up: over all words, and over all but the first */
    cf edge;                /* those of `rest` that compare the last piece of a bit with the first of the next */
    float rest_spread;      /* the sizes squared of those of `rest`, added up: what its score is measured against */
    float energy;           /* power of the chips of all words */
    float first;            /* score of the first word */
    int found;              /* all its words were there: it is reported when all of it is in */
    long long due;          /* filtered sample at which its next word is all in, or all of it */
} sat_trial;

struct sat {
    sat_trial trial[SAT_TRIALS];
    long long soonest;                  /* the earliest `due` of them */
    float was[SAT_KINDS][2][2];         /* per word and code: the scores one and two steps back */
    long long quiet[SAT_KINDS][2];      /* no new first word before this sample: a burst is under way */
};

static unsigned char GOLD_CHIPS[2][2047];

/* table 62: the Gold codes SS0 and SS1, 2047 chips each, the highest bit of each byte first; the
   last bit of the last byte is not part of them */
static void sat_tables(void) {
    static const char *hex[2] = {
        "04614F298EA36313B481443D35C9BCDF0605D33EA313DEDAC937F6C02D5A81B7ED4B4377310DDF991C49E17131C11230589E809EACE783ABD89AAD"
        "245689BBC237EADB49F84D80B92CE3F1981C8606454C3125686A3F1F9B62CC2D424BE19F2C0FF0844F313CB44005B6FDD2D4E863A95662B60880DA"
        "DD07AA3776C78A8181BD953179E40DEB928CA4D1A6FF4547C7F909D1D22C4602B1B5B2836B57D0BFC34CD62A260AEBC1D858490AFBCFDA62FD4160"
        "FDF70FA28EA490B0AD37FD2EE42B75E64663ABFA55243D93CF4E72CE0238B777959730867E242E8081C29726322A7190CB367917A5D4493604215F"
        "1E54A288D662ADE04761A789ED8134881AD0BE5A",
        "410B5766A0D19436C2948C6010FF81065184E380EBFEB5C2265DAEA71222D29418CF31C03C6AC0F547EF46F602BEC22253DA4A628D737B48B541FB"
        "E5EE62D31B407FE372E2A3AA691EFCBDD7B2A4D3757229EA163ADD72E0702705B32D7E0311968F14752B72DABAA7B3BFDB916217DDE2AE49E88CDD"
        "5E3654F7CE8CA6726632A34C88A2867F2A47D80054387E3D15CA5615C8A250CB0C5CFB0E9C129AB384E7F6DE42B4237C9155EE6DA48B90CEFEC0D0"
        "139DF7819B4CD99D1E582738ADC6BEBA8399E9932CB7C6117E40D44991034DF584DDBC91F71192E938295FBB6F2F53A59733FB66D341D149345F6F"
        "C020566C388805E147C1E3A37D9B3ACEF1781F1E"};
    for (int code = 0; code < 2; code++)
        for (int i = 0; i < 2047; i++) {
            char c = hex[code][i / 4];
            GOLD_CHIPS[code][i] = (c <= '9' ? c - '0' : c - 'A' + 10) >> (3 - i % 4) & 1;
        }
}

/* The chips of a sync word that starts at chip `at` of its burst: first the real parts of all of
   them, then the imaginary parts. Where a word comes back matters for the Gold code, which runs
   on, and for pi/4-QPSK, where every other symbol of a burst is turned (A5-2.10). */
static void sat_word(int kind, int code, long long at, float *ref) {
    /* table 1: the words of 27 and of 48 symbols for satellites */
    const char *bits = kind == WORD_27 ? "010001010010010000000110011" : "000100011110011011000001010111011010110111101000";
    int chips = SAT_SYNC[kind].chips;
    for (int i = 0; i < chips; i++) {
        long long n = at + i;
        cf v;
        if (kind == WORD_27) v = symbol(bits[i] - '0', bits[i] - '0', (int)(n & 1));
        else if (kind == WORD_48) v = 1 - 2 * (bits[i] - '0');
        else if (kind == GOLD) v = 1 - 2 * ((bits[i / 8] - '0') ^ GOLD_CHIPS[code][n % 2047]);
        else v = 1 - 2 * ((bits[i / 2] - '0') ^ (n % 4 == 2));
        ref[i] = crealf(v);
        ref[chips + i] = cimagf(v);
    }
}

/* what sat_fit finds */
typedef struct {
    cf turn, edge;          /* the comparisons between pieces added up, and those of them from bit to bit */
    float spread;           /* their sizes squared, added up */
    float energy;           /* power of the chips */
    float score;
} sat_match;

/* The score of `words` words: how far their comparisons point one way. 1 for the word alone, less
   with noise on it, and for noise alone about 1 over the root of the number of comparisons. It is
   measured against the sizes of the comparisons one by one, not against the power of the word as
   a whole: a few strong chips, as where a burst begins, then count as the few they are. */
static float sat_score(cf turn, float spread, int kind, int words) {
    int comparisons = (SAT_SYNC[kind].chips / SAT_SYNC[kind].piece - 1) * words;
    return cabsf(turn) / sqrtf(comparisons * spread + 1e-30f);
}

/* How well the signal from filtered sample `start` on fits a word. This is where the time of a
   satellite channel goes, so the loops are plain ones over floats lying side by side, which a
   compiler turns into vector code. */
static sat_match sat_fit(const channel *c, long long start, const float *ref, int kind) {
    const int chips = SAT_SYNC[kind].chips, piece = SAT_SYNC[kind].piece, pieces = chips / piece;
    long long row = start % SPS * 2 * SAT_ROW + start / SPS % SAT_ROW;
    const float *re = c->sat_re + row, *im = c->sat_im + row, *ref_re = ref, *ref_im = ref + chips;

    /* each chip against the word (only the word in pi/4-QPSK has imaginary parts) */
    float a[SAT_LONGEST], b[SAT_LONGEST], e = 0;
    if (kind == WORD_27)
        for (int k = 0; k < chips; k++) {
            a[k] = re[k] * ref_re[k] + im[k] * ref_im[k];
            b[k] = im[k] * ref_re[k] - re[k] * ref_im[k];
        }
    else
        for (int k = 0; k < chips; k++) {
            a[k] = re[k] * ref_re[k];
            b[k] = im[k] * ref_re[k];
        }
    for (int k = 0; k < chips; k++) e += re[k] * re[k] + im[k] * im[k];

    /* the chips of a piece added up */
    if (piece == 2)
        for (int j = 0; j < pieces; j++) {
            a[j] = a[2 * j] + a[2 * j + 1];
            b[j] = b[2 * j] + b[2 * j + 1];
        }

    /* each piece against the one before it */
    float sum_re = 0, sum_im = 0, spread = 0;
    for (int j = 1; j < pieces; j++) {
        float x = a[j] * a[j - 1] + b[j] * b[j - 1], y = b[j] * a[j - 1] - a[j] * b[j - 1];
        sum_re += x;
        sum_im += y;
        spread += x * x + y * y;
    }
    sat_match m = {sum_re + I * sum_im, 0, spread, e, 0};
    m.score = sat_score(m.turn, spread, kind, 1);

    /* with a Gold code, the same once more for the pieces on both sides of a new bit (see sat_word_there) */
    if (kind == GOLD && m.score >= SAT_SYNC[kind].first / 2)
        for (int j = 4; j < pieces; j += 4) m.edge += (a[j] + I * b[j]) * (a[j - 1] - I * b[j - 1]);
    return m;
}

/* Is it the sync word, or only its Gold code? A piece is two chips and a bit is eight, so three
   comparisons in four are between pieces of one bit. Those come out the same for any bits under
   the code, and the code comes round every 2047 chips: by the score alone, data would pass for a
   sync word 16 times a second. The fourth comparison is from one bit to the next. With the sync
   word there it points the way the other three do, and as strongly; with other bits it points
   nowhere. So the bit-to-bit comparisons, 47 of the 191 in a word, are measured along the other
   144: 1 is the sync word, 0 is not. Like the score, this is asked of the words behind the first:
   two formats share the first word, and what tells them apart is where the next ones are. */
static float sat_word_there(cf turn, cf edge) {
    cf within = turn - edge;
    return (144.f / 47) * crealf(edge * conjf(within)) / (power(within) + 1e-30f);
}

/* the carrier offset in Hz that a sum of comparisons shows */
static double sat_hz(const channel *c, cf turn, int kind) {
    return cargf(turn) / (2 * PI) * c->rate / SAT_SYNC[kind].piece;
}

/* filtered sample of chip `chip` of a burst on trial: a carrier that is off by so many parts in
   a million goes with a clock that is off by as many, for the sender's motion and for an error
   of this receiver's own clock alike */
static double sat_at(const channel *c, const sat_trial *b, long long chip) {
    int kind = SATS[b->format].kind;
    return b->t + chip * SPS * (1 - sat_hz(c, b->turn, kind) / c->hz);
}

/* Did a burst on trial show its sync words where its format puts them? */
static int sat_is_one(const sat_trial *b) {
    int kind = SATS[b->format].kind;
    return sat_score(b->rest, b->rest_spread, kind, b->words - 1) >= SAT_SYNC[kind].rest &&
           (kind != GOLD || sat_word_there(b->rest, b->edge) >= SAT_THERE);
}

/* It did. The other trials that this burst set off are over (not those from before it: they may be
   of a longer burst that is still under way), and no new one starts on its sync words until it has
   ended. It is reported then, with all of it in for -o. */
static void sat_accept(channel *c, sat_trial *b) {
    struct sat *s = c->sat;
    int kind = SATS[b->format].kind;
    long long end = (long long)sat_at(c, b, SATS[b->format].chips);
    for (int i = 0; i < SAT_TRIALS; i++) {
        sat_trial *o = &s->trial[i];
        if (o->on && o != b && !o->found && SATS[o->format].kind == kind && o->code == b->code && o->t > b->t - SPS && o->t < end) o->on = 0;
    }
    if (end > s->quiet[kind][b->code]) s->quiet[kind][b->code] = end;
    b->found = 1;
    b->due = end + (long long)(.002 * c->rate * SPS);
}

/* a burst that showed them; `cut`: the input ended before the burst did */
static void sat_report(channel *c, const sat_trial *b, int cut) {
    int f = b->format, kind = SATS[f].kind;
    double when = seconds(c, b->t), length = (double)SATS[f].chips / c->rate;

    printf("burst at %.4f s on channel %s (%.4f MHz)\n", when, c->name, c->hz / 1e6);
    printf("  found:  first sync word %.2f, the %d behind it %.2f, ", b->first, b->words - 1, sat_score(b->rest, b->rest_spread, kind, b->words - 1));
    if (kind == GOLD) printf("bits under the code %.2f, ", sat_word_there(b->rest, b->edge));
    printf("carrier %+.0f Hz, level %.1f dB\n", sat_hz(c, b->turn, kind),
           10 * log10(b->energy / ((double)b->words * SAT_SYNC[kind].chips) + 1e-30));
    printf("  format: VDE-SAT, link ID %s, bandwidth %d kHz, %s, roll-off %.2f\n", SATS[f].id, c->khz, SATS[f].sent, c->roll);
    printf("  decode: sync word of %s", SAT_SYNC[kind].name);
    if (kind == GOLD) printf(" (SS%d)", b->code);
    printf(", %d of them %d %s apart, in a burst of %.3f s\n", SATS[f].words, SATS[f].apart / (kind == GOLD ? 8 : kind == SHORT ? 2 : 1),
           kind == GOLD || kind == SHORT ? "bits" : "symbols", length);
    if (folder && !cut) save(c, "sat", when, length);
    printf("  data:   not decoded: bursts from satellites are only found%s\n", cut ? "; this one was cut off by the end of the file" : "");
    c->found++;
}

/* The next sync word of a burst on trial is all in: add it. Returns 0 when the trial is over. */
static int sat_next(channel *c, sat_trial *b) {
    int f = b->format, kind = SATS[f].kind, chips = SAT_SYNC[kind].chips;
    if (b->found) {
        sat_report(c, b, 0);
        return 0;
    }
    float ref[2 * SAT_LONGEST];
    sat_match best = {0, 0, 0, 0, -1};
    double best_at = 0;

    /* where the word should be, and a sample to each side. For pi/4-QPSK both ways of turning are
       tried: A5-2.10 can be read either way on which of the words that come back are turned. */
    long long first = (long long)b->words * SATS[f].apart;
    double at = sat_at(c, b, first);
    for (int way = 0; way < (kind == WORD_27 ? 2 : 1); way++) {
        sat_word(kind, b->code, first + way, ref);
        for (int d = -1; d <= 1; d++) {
            long long start = (long long)floor(at + .5) + d;
            sat_match m = sat_fit(c, start, ref, kind);
            if (m.score > best.score) {
                best = m;
                best_at = start - first * SPS * (1 - sat_hz(c, b->turn, kind) / c->hz);
            }
        }
    }
    b->t = best_at;
    b->turn += best.turn;
    b->rest += best.turn;
    b->edge += best.edge;
    b->rest_spread += best.spread;
    b->energy += best.energy;
    b->words++;

    if (b->words < SATS[f].words) {
        if (b->words == 1 + SAT_EARLY && sat_score(b->rest, b->rest_spread, kind, SAT_EARLY) < SAT_SYNC[kind].rest / 2) return 0;
        b->due = (long long)ceil(sat_at(c, b, (long long)b->words * SATS[f].apart + chips)) + 2;
        return 1;
    }
    if (!sat_is_one(b)) return 0;
    sat_accept(c, b);
    return 1;
}

/* a first sync word was found at filtered sample `t`: one trial for each format it may start */
static void sat_start(channel *c, int kind, int code, long long t, sat_match m) {
    struct sat *s = c->sat;
    for (int f = 0; f < SAT_COUNT; f++) {
        if (SATS[f].rate != c->rate || SATS[f].kind != kind) continue;
        sat_trial *b = NULL;
        for (int i = 0; i < SAT_TRIALS && !b; i++)
            if (!s->trial[i].on) b = &s->trial[i];
        if (!b) return;         /* all in use: this one is let go */
        *b = (sat_trial){.on = 1, .format = f, .code = code, .t = (double)t, .words = 1,
                         .turn = m.turn, .energy = m.energy, .first = m.score};
        b->due = (long long)ceil(sat_at(c, b, SATS[f].apart + SAT_SYNC[kind].chips)) + 2;
        if (b->due < s->soonest) s->soonest = b->due;
    }
}

/* One more filtered sample of a satellite channel. The samples are kept in SPS rows, one for each
   place within a chip, real and imaginary parts apart, so that the chips of a word lie side by
   side; and every row is written twice over, so that a word never wraps around its end. */
static void sat_sample(channel *c, cf v) {
    struct sat *s = c->sat;
    long long n = c->made, row = n % SPS * 2 * SAT_ROW + n / SPS % SAT_ROW;
    c->sat_re[row] = c->sat_re[row + SAT_ROW] = crealf(v);
    c->sat_im[row] = c->sat_im[row + SAT_ROW] = cimagf(v);

    /* the bursts on trial whose next word is in */
    if (n >= s->soonest && n < c->ended) {
        s->soonest = LLONG_MAX;
        for (int i = 0; i < SAT_TRIALS; i++) {
            sat_trial *b = &s->trial[i];
            while (b->on && n >= b->due) b->on = sat_next(c, b);
            if (b->on && b->due < s->soonest) s->soonest = b->due;
        }
    }
    /* at the end of the input, what is left of them: the earliest first, as that one takes the
       trials with it that its later sync words set off */
    while (n == c->ended) {
        sat_trial *b = NULL;
        for (int i = 0; i < SAT_TRIALS; i++)
            if (s->trial[i].on && (!b || s->trial[i].t < b->t)) b = &s->trial[i];
        if (!b) break;
        if (!b->found && b->words > SAT_EARLY && sat_is_one(b)) sat_accept(c, b);
        if (b->found) sat_report(c, b, sat_at(c, b, SATS[b->format].chips) > n + FILTER_SPAN * SPS);
        b->on = 0;
    }
    if (n % SAT_STEP || n >= c->ended) return;

    /* a first word: the top of a peak in the score, looked for one step back so that the samples
       to both sides of it are in */
    for (int kind = 0; kind < SAT_KINDS; kind++) {
        if (!c->sat_ref[kind]) continue;
        long long start = n - (long long)(SAT_SYNC[kind].chips - 1) * SPS, top = start - SAT_STEP;
        if (top < 1) continue;
        for (int code = 0; code < SAT_SYNC[kind].codes; code++) {
            const float *ref = c->sat_ref[kind] + code * 2 * SAT_SYNC[kind].chips;
            float *was = s->was[kind][code], now = sat_fit(c, start, ref, kind).score;
            float mid = was[0], old = was[1];
            was[1] = mid;
            was[0] = now;
            if (mid < SAT_SYNC[kind].first || mid < old || mid <= now || top < s->quiet[kind][code]) continue;

            /* the samples between the steps may fit better still */
            long long best_at = top;
            sat_match best = sat_fit(c, top, ref, kind);
            for (int d = -1; d <= 1; d += 2) {
                sat_match m = sat_fit(c, top + d, ref, kind);
                if (m.score > best.score) {
                    best = m;
                    best_at = top + d;
                }
            }
            sat_start(c, kind, code, best_at, best);
        }
    }
}

/* gets a satellite channel ready: the first sync word of every format it may carry */
static void sat_setup(channel *c) {
    c->sat = need(sizeof *c->sat);
    c->sat->soonest = LLONG_MAX;
    c->sat_re = need(sizeof(float) * SPS * 2 * SAT_ROW);
    c->sat_im = need(sizeof(float) * SPS * 2 * SAT_ROW);
    for (int f = 0; f < SAT_COUNT; f++) {
        int kind = SATS[f].kind;
        if (SATS[f].rate != c->rate || c->sat_ref[kind]) continue;
        c->sat_ref[kind] = need(sizeof(float) * 2 * SAT_SYNC[kind].chips * SAT_SYNC[kind].codes);
        for (int code = 0; code < SAT_SYNC[kind].codes; code++) sat_word(kind, code, 0, c->sat_ref[kind] + code * 2 * SAT_SYNC[kind].chips);
    }
}

/* ================================================================================================
   DSC on channel 70: 1200 bits a second, 1300 Hz for a 1 and 2100 Hz for a 0, on an FM carrier

   References are to Annex 1 of Recommendation ITU-R M.493-16.

   The signal (M.493 1.3.2, 1.4): an audio tone of 1700 Hz that is shifted to 1300 Hz for a 1 (the
   standard's Y) and to 2100 Hz for a 0 (its B), 1200 bits a second within 30 parts in a million,
   on an FM sender with pre-emphasis and a modulation index of 2.0.

   A call (M.493 2, figure A1-1) is a row of characters of 10 bits. It is sent as two rows woven
   together, the second (the standard's RX) five places behind the first (its DX), so every
   character comes twice, 50 bits apart (M.493 1.2.1):

       place      0    1    2    3   ...   12     13    14     15    16      17     18      19
       first    125       125       ...  format       format       char 2         char 3
       second        111       110  ...         105          104          format         format

   In front of place 0 comes a dot pattern, 20 bits of 1 and 0 in turn on VHF (M.493 3.4.2).
   Places 0 to 11 are the phasing sequence (M.493 3.2): 125 six times in the first row, 111
   counting down to 104 in the second. Then the call: the format twice, the characters of
   tables A1-4.1 to A1-4.10.1, an end character, and the error check. Character j of the call sits
   at places 12 + 2j and 17 + 2j. Behind the error check the first row sends the end character
   twice more (M.493 9), so that the second row can finish.

   Not read: the expansion with a finer position that may follow a call as a small call of its own
   (ITU-R M.821, table A1-4.11). Not accepted: the formats 103, 110 and 124, which table A1-3 keeps
   for older services and says not to use any further, and 121, which is not for calling.
   ================================================================================================ */

#define DSC_RATE 48000          /* samples a second channel 70 is read at */
#define DSC_BIT 40              /* samples a bit */
#define DSC_CHAR (10 * DSC_BIT) /* samples a character */
#define DSC_DOTS (20 * DSC_BIT) /* the dot pattern in front of place 0 (M.493 3.4.2) */
#define DSC_RING (1 << 17)      /* samples kept: 2.7 s, the longest call is 0.9 s */
#define DSC_MOST 112000         /* most samples read for one find */
#define DSC_PIECE 2400          /* 50 ms: the power on the channel is taken over pieces this long */
#define DSC_PIECES 100          /* 5 s of them are kept: the quietest one is the channel without a call */
#define DSC_GATE 1.41f          /* 1.5 dB over that opens the gate; noise alone opened it at 1 dB */
#define DSC_BEFORE 21600        /* 0.45 s: a weak call may be under way this long before the gate opens */
#define DSC_AFTER 16800         /* 0.35 s with the gate shut: the call is over */
#define DSC_LONGEST 72000       /* 1.5 s: a stretch is read after this long even if it goes on */
#define DSC_TIMINGS 8           /* bit timings tried */
#define DSC_TILTS 2             /* ways of weighing the two tones tried */
#define DSC_BLOCK 8192          /* points of the spectrum the carrier is looked for in, at 12 kS/s: 0.68 s */
#define DSC_STEADY 1920         /* 40 ms: the phase of the carrier is its average over this long */

static struct {
    cf y[DSC_RING];                 /* channel 70 at 48 kS/s */

    /* the gate */
    double sum;                     /* power of the piece under way */
    float piece[DSC_PIECES];        /* power of the last pieces */
    long long pieces;               /* how many there were */

    /* a stretch with the gate open */
    int open;
    long long first, last;          /* first and last sample at which it was */
    float quiet;                    /* the quietest piece before it opened */
    long long done;                 /* calls are reported up to this sample */
} dsc;

/* the two tones over one bit */
static cf dsc_low[DSC_BIT], dsc_high[DSC_BIT];

static void dsc_tables(void) {
    for (int m = 0; m < DSC_BIT; m++) {
        dsc_low[m] = cexpf(-2 * (float)PI * I * 1300 * m / DSC_RATE);
        dsc_high[m] = cexpf(-2 * (float)PI * I * 2100 * m / DSC_RATE);
    }
}

/* ---- reading a call ---- */

/* Ten bits, the first received first: seven information bits, lowest first, then the number of
   zeros among them, highest bit first (M.493 1.1.1, table A1-1). -1 when that number does not fit. */
static int dsc_char(const float *s) {
    int v = 0, zeros = 0, count = 0;
    for (int i = 0; i < 7; i++) {
        v |= (s[i] > 0) << i;
        zeros += !(s[i] > 0);
    }
    for (int i = 7; i < 10; i++) count = count << 1 | (s[i] > 0);
    return zeros == count ? v : -1;
}

/* Character j of a call whose place 0 is at bit p0, from its two copies. They are added bit by
   bit. If that fails, a copy that is right on its own counts; if neither is, the weakest bit of the
   sum is turned. */
static int dsc_twice(const float *s, int p0, int j) {
    const float *a = s + (p0 + (12 + 2 * j) * 10), *b = a + 50;      /* p0 may be negative, the sum is not */
    float sum[10];
    int weak = 0;
    for (int i = 0; i < 10; i++) {
        sum[i] = a[i] + b[i];
        if (fabsf(sum[i]) < fabsf(sum[weak])) weak = i;
    }
    int both = dsc_char(sum), first = dsc_char(a), second = dsc_char(b);
    if (both >= 0) return both;
    if (first >= 0 && (second < 0 || second == first)) return first;
    if (second >= 0 && first < 0) return second;
    sum[weak] = -sum[weak];
    return dsc_char(sum);
}

/* Characters as two digits each (table A1-2). Nothing if one of them is not a number (126 stands
   for no information). An MMSI is five characters; its tenth digit is a filler, 0 (M.493 5.2). */
static int dsc_digits(const int *s, int count, char *out) {
    for (int i = 0; i < count; i++) {
        if (s[i] < 0 || s[i] > 99) {
            *out = 0;
            return 0;
        }
        out[2 * i] = '0' + s[i] / 10;
        out[2 * i + 1] = '0' + s[i] % 10;
    }
    out[2 * count] = 0;
    return 1;
}

/* the six formats of M.493 4.1 */
static const char *DSC_FORMATS[] = {"102 call to ships in an area", "112 distress alert", "114 call to a group",
                                    "116 call to all ships", "120 call to one station",
                                    "123 call to one station, automatic service"};
/* The categories of M.493 6 and table A1-3. 106 was "ship's business" in older editions; M.493-16
   uses it for the automatic connection system on MF and HF (table A1-4.9.2). */
static const char *DSC_CATEGORIES[] = {"100 routine", "106 automatic connection", "108 safety", "110 urgency", "112 distress"};

/* The characters of a call, from the format to the error check (the last two are the end
   character and the check). 0 if they do not make a call. Says who calls whom if asked to print.

   The layouts, each ending in end character and error check:
       distress alert (M.493 8.1, table A1-4.1):
           112, who (5), nature of distress 100 to 110, position (5), time (2), how to go on (1)
       all other calls (M.493 8.2, 8.3, tables A1-4.2 to A1-4.10.1):
           format, address (5; none in a call to all ships), category, who (5), first telecommand,
           and what belongs to that telecommand
   The end character (M.493 9): 117 asks for an acknowledgement and is for calls to one station
   only; 122 is an acknowledgement, of a call to one station or of a distress relay; 127 otherwise.
   The tables allow less than this accepts: a call to all ships, say, is never routine. A call with
   the right error check that only breaks such a rule is still shown. */
static int dsc_call(const int *s, int n, int print) {
    int at = 1, size = n - 2, end = s[n - 2], about = 0;        /* at: where the category is */
    char from[12], to[12] = "", digits[16];

    if (size < 6) return 0;
    if (s[0] == 112) {
        /* a distress alert is always the same 17 characters and ends in 127 (table A1-4.1) */
        if (n != 17 || end != 127 || !dsc_digits(s + 1, 5, from)) return 0;
        if (s[6] < 100 || s[6] > 110 || !dsc_digits(s + 7, 7, digits) || s[14] < 100 || s[14] > 126) return 0;
        /* the position starts with a quadrant from 0 to 3, or is all nines; the time is one, or 8888 (M.493 8.1.2, 8.1.3) */
        if ((s[7] > 39 && s[7] != 99) || ((s[12] > 23 || s[13] > 59) && s[12] != 88)) return 0;
    } else {
        int one_station = s[0] == 120 || s[0] == 123;
        if (s[0] == 102) at = 6;    /* an area takes the five characters of an address */
        else if (s[0] == 114 || one_station) {
            if (!dsc_digits(s + 1, 5, to)) return 0;
            at = 6;
        } else if (s[0] != 116) return 0;
        if (at + 7 > size || !dsc_digits(s + at + 1, 5, from)) return 0;
        if (!strcmp(NAMED(DSC_CATEGORIES, s[at]), "unknown") || s[at + 6] < 100 || s[at + 6] > 126) return 0;

        /* M.493 9: 117 only in a call to one station; 122 there too, and in the acknowledgement
           of a distress relay to a group or to all ships (table A1-4.4), whose category is distress */
        if (end == 117 && !one_station) return 0;
        if (end == 122 && !one_station && s[at] != 112) return 0;

        /* a relay or an acknowledgement of distress holds the whole alert it is about (tables A1-4.2 to A1-4.4) */
        about = s[at] == 112 && (s[at + 6] == 112 || s[at + 6] == 110);
        if (about && size != at + 21) return 0;
    }
    if (!print) return 1;

    printf("  message: %s", NAMED(DSC_FORMATS, s[0]));
    if (s[0] != 112) printf(", %s", NAMED(DSC_CATEGORIES, s[at]));
    printf(", from %.9s%s%.9s", from, *to ? " to " : "", to);
    /* M.493 8.6: an acknowledgement of distress by the ship in distress itself takes its alert back */
    if (about && s[at + 6] == 110 && !memcmp(s + at + 1, s + at + 7, 5 * sizeof *s)) printf(", which cancels its own distress alert");
    printf("\n  message: characters");
    for (int i = 0; i < n; i++) printf(" %d", s[i]);
    printf("\n");
    return 1;
}

/* The official sentence for a received call, $--DSC of NMEA 0183 (not an ITU text):
     format, who calls, category, nature of distress or first telecommand,
     how to go on or second telecommand, position or frequency, time or telephone number,
     who is in distress and the nature (only for a relay or an acknowledgement of distress),
     R / B / S for the end character (acknowledgement asked, given, neither),
     E if an expansion follows: that is not read here, so it stays empty.
   Numbers from 100 up are written by their last two digits.

   What follows the first telecommand, by M.493:
       a relay or an acknowledgement of distress (8.2, tables A1-4.2 to A1-4.4): one telecommand
           only, 112 or 110, then the alert it is about: who (5), nature, position (5), time (2),
           how to go on
       otherwise (8.3) a second telecommand, and then one of:
           two channels or frequencies of three characters each, the second often three times 126
               (8.3.2, table A1-5; a VHF channel is written 90 and the channel number)
           the answer to a position request: position (5), a 126, time (2) (8.3.2.3, table A1-7)
           on MF and HF: 55, position (5) (table A1-6)
           with format 123: one channel, then a telephone number (8.3.3, table A1-4.10.1) */
static void dsc_nmea(const int *s, int n) {
    char who[24], first[4] = "", second[4] = "", place[32] = "", time[24] = "", whose[24] = "", nature[4] = "";
    const char *time_or_number = time;
    int size = n - 2, category = 112;

    if (s[0] == 112) {
        dsc_digits(s + 1, 5, who);
        sprintf(first, "%02d", s[6] % 100);
        dsc_digits(s + 7, 5, place);
        dsc_digits(s + 12, 2, time);
        sprintf(second, "%02d", s[14] % 100);
    } else {
        int at = s[0] == 116 ? 1 : 6, p = at + 7;
        category = s[at];
        dsc_digits(s + at + 1, 5, who);
        sprintf(first, "%02d", s[at + 6] % 100);

        int about_distress = category == 112 && (s[at + 6] == 112 || s[at + 6] == 110);
        if (about_distress && p + 14 <= size) {     /* a relay or an acknowledgement carries the alert it is about */
            dsc_digits(s + p, 5, whose);
            sprintf(nature, "%02d", s[p + 5] % 100);
            dsc_digits(s + p + 6, 5, place);
            dsc_digits(s + p + 11, 2, time);
            sprintf(second, "%02d", s[p + 13] % 100);
        } else {
            if (p < size) sprintf(second, "%02d", s[p++] % 100);
            if (s[at + 6] == 121 && p + 5 <= size && dsc_digits(s + p, 5, place)) {
                /* the answer to a position request on VHF: the position, a 126, the time */
                p += 5 + (p + 5 < size && s[p + 5] == 126);
                if (p + 2 <= size) dsc_digits(s + p, 2, time);
            } else if (p + 6 <= size && s[p] == 55) {       /* on MF and HF, 55 announces a position */
                dsc_digits(s + p + 1, 5, place);
                if (p + 8 <= size) dsc_digits(s + p + 6, 2, time);
            } else if (p + 3 <= size) {
                int given = dsc_digits(s + p, 3, place);    /* the channel or frequency to go to */
                p += 3;
                if (s[0] != 123) {
                    if (given && p + 3 <= size) dsc_digits(s + p, 3, place + 6);    /* and the one to send on, if given */
                } else if (p < size && size - p <= 9 && (s[p] == 105 || s[p] == 106) && dsc_digits(s + p + 1, size - p - 1, time)) {
                    /* automatic service: a telephone number, two digits a character. 105 in front
                       says that it has an odd number of digits: the first one is then a filler */
                    time_or_number = time + (s[p] == 105 && *time);
                }
            }
        }
    }

    char line[160];
    char end = s[size] == 117 ? 'R' : s[size] == 122 ? 'B' : 'S';
    int len = snprintf(line, sizeof line, "CDDSC,%02d,%s,%02d,%s,%s,%s,%s,%s,%s,%c,", s[0] % 100, who, category % 100, first,
                       second, place, time_or_number, whose, nature, end);
    int sum = 0;
    for (int i = 0; i < len; i++) sum ^= line[i];
    printf("  nmea:   $%s*%02X\n", line, sum);
}

/* Is bit p0 place 0 of a call? The phasing sequence tells: 125 at the even places 0 to 10, and
   111 counting down to 104 at the odd places 1 to 15 (M.493 3.2). Three of those in their right
   places are enough, wherever they are, as long as they are not all three a 125 (M.493 3.3: "two
   DXs and one RX, or two RXs and one DX, or three RXs", "in either consecutive or non-consecutive
   positions"). */
static int dsc_phased(const float *s, int bits, int p0) {
    int first = 0, second = 0;
    for (int k = 0; k < 8; k++) {
        int a = p0 + 20 * k, b = a + 10;
        if (k < 6 && a >= 0 && a + 10 <= bits) first += dsc_char(s + a) == 125;
        if (b >= 0 && b + 10 <= bits) second += dsc_char(s + b) == 111 - k;
    }
    return second >= 1 && first + second >= 3;
}

/* A distress alert or a call to all ships has no address to tell it from a misread call, so its
   format has to be read right twice of the four times it is sent (M.493 4.2: "receiver decoders
   must detect the format specifier character twice for distress alerts and all ships calls"). */
static int dsc_format_sure(const float *s, int p0, int format) {
    int seen = 0;
    if (format != 112 && format != 116) return 1;
    for (int k = 0; k < 2; k++)
        seen += (dsc_char(s + (p0 + (12 + 2 * k) * 10)) == format) + (dsc_char(s + (p0 + (17 + 2 * k) * 10)) == format);
    return seen >= 2;
}

/* Looks in a row of bits for a call whose place 0 is at bit *from or later. The phasing sequence
   tells where place 0 is; then an end character (117, 122 or 127: M.493 9) has to be followed by
   an error check that fits. The check is the characters added up bit by bit, from the format,
   counted once, to the end character, counted once (M.493 10.2). Returns the number of characters,
   with the bit of place 0 in *p0 and where to look on in *from. */
static int dsc_frame(const float *s, int bits, int *from, int *sym, int *p0) {
    for (*p0 = *from; *p0 + 200 <= bits; ++*p0) {
        if (!dsc_phased(s, bits, *p0)) continue;

        /* j: where the end character would be; the error check behind it comes last at place 19 + 2j */
        for (int j = 8, end; j <= 40 && (end = *p0 + (20 + 2 * j) * 10) <= bits; j++) {
            int last = dsc_twice(s, *p0, j), check = 0, n = 0;
            if (last != 117 && last != 122 && last != 127) continue;
            for (int k = 1; k <= j + 1; k++) {
                int v = dsc_twice(s, *p0, k);
                if (v < 0 && k == 1) v = dsc_twice(s, *p0, 0);      /* the format is sent twice */
                if (v < 0) {
                    n = 0;
                    break;
                }
                sym[n++] = v;
                if (k <= j) check ^= v;
            }
            if (!n || check != sym[n - 1]) continue;

            /* The first ending whose check fits is the ending. Behind it the end character comes
               twice more, which would pass as another ending with a check that fits. */
            if (!dsc_call(sym, n, 0) || !dsc_format_sure(s, *p0, sym[0])) break;
            *from = end;
            return n;
        }
    }
    *from = bits;
    return 0;
}

struct dsc_read {
    int n, sym[44];         /* its characters */
    int votes[2];           /* how many timings gave it so, by discriminator and against the carrier */
    double hz;              /* its carrier, if it was read against it */
    long long start;        /* sample of place 0 */
};

/* Audio by FM discriminator: how far the phase turns from one sample to the next. A carrier that
   is off tune is a constant in that: taken off. */
static void dsc_discriminator(long long from, int n, float *audio) {
    const int M = DSC_RING - 1;
    float clean = 0, was = 0;
    for (int i = 0; i < n; i++) {
        cf z = dsc.y[(from + i) & M] * conjf(dsc.y[(from + i - 1) & M]);
        float a = atan2f(cimagf(z), crealf(z));
        clean = a - was + .98f * clean;
        was = a;
        audio[i] = clean;
    }
}

/* Audio without a discriminator. A call with the modulation index of the standard leaves some of
   its power in the carrier itself: a line in the spectrum, the highest one within 2400 Hz of the
   centre, looked for in blocks of 0.68 s that overlap by half. With that carrier taken off, its
   phase at each sample is the average over the 40 ms around it, and the audio is what the signal
   does at right angles to it. Noise only adds to this audio, where a discriminator in much noise
   loses the signal altogether. Not read this way: a call that leaves nothing in its carrier
   (an index near 2.4, or wide FM), and the weaker of two senders in one stretch. The
   discriminator is there for those. Returns the carrier, in Hz from the centre. */
static double dsc_coherent(long long from, int n, float *audio) {
    static double complex line[DSC_BLOCK];
    static cf mixed[DSC_MOST], sum[DSC_MOST + 1];
    const int M = DSC_RING - 1, L = DSC_BLOCK - 1, span = 4 * DSC_BLOCK;
    double top = -1, hz = 0;

    for (int start = 0; start == 0 || start + span / 2 <= n; start += span / 2) {
        memset(line, 0, sizeof line);
        for (int i = 0; i < span && start + i < n; i++) line[i / 4] += dsc.y[(from + start + i) & M];
        fft(line, DSC_BLOCK);
        for (int k = -DSC_BLOCK / 5; k <= DSC_BLOCK / 5; k++) {     /* 2400 Hz to each side, 1.46 Hz a line */
            double a = cabs(line[k & L]);
            if (a > top) {
                double lo = cabs(line[(k - 1) & L]), hi = cabs(line[(k + 1) & L]);      /* the top lies between two lines */
                top = a;
                hz = (k + (lo < a && hi < a ? .5 * (lo - hi) / (lo - 2 * a + hi) : 0)) * (DSC_RATE / 4.) / DSC_BLOCK;
            }
        }
    }

    double complex w = 1, step = cexp(-2 * PI * I * hz / DSC_RATE);
    sum[0] = 0;
    for (int i = 0; i < n; i++, w *= step) {
        mixed[i] = dsc.y[(from + i) & M] * (cf)w;
        sum[i + 1] = sum[i] + mixed[i];
    }
    for (int i = 0; i < n; i++) {
        int a = i < DSC_STEADY / 2 ? 0 : i - DSC_STEADY / 2, b = i + DSC_STEADY / 2 > n ? n : i + DSC_STEADY / 2;
        cf carrier = sum[b] - sum[a];
        audio[i] = cimagf(mixed[i] * conjf(carrier)) / (cabsf(carrier) + 1e-30f);
    }
    return hz;
}

/* Reads the calls in the audio of samples `from` to `from + n` of channel 70 and adds them to the
   `found` readings there are; `coherent` says which audio it is, made with the carrier `hz`. There
   is no clock recovery: eight bit timings are tried, each with
   the two tones taken as equally loud and with the low one taken as 1.6 times weaker, which is how
   it leaves a discriminator (the sender's pre-emphasis lifts 2100 Hz over 1300 Hz by their ratio:
   M.493 1.3.2). A sender within the 30 parts in a million of the standard drifts a fortieth of a
   bit over the longest call; one that is 2000 off is often not read. Returns how many different
   readings there are now; one that came out only once is too often wrong. */
static int dsc_read(const float *audio, int coherent, double hz, long long from, int n, struct dsc_read *calls, int most,
                    int found) {
    static float soft[DSC_TILTS][DSC_MOST / DSC_BIT + 1];

    for (int timing = 0; timing < DSC_TIMINGS; timing++) {
        int shift = timing * DSC_BIT / DSC_TIMINGS, bits = (n - shift) / DSC_BIT;
        for (int k = 0; k < bits; k++) {
            cf low = 0, high = 0;
            const float *a = audio + shift + DSC_BIT * k;
            for (int m = 0; m < DSC_BIT; m++) {
                low += a[m] * dsc_low[m];
                high += a[m] * dsc_high[m];
            }
            soft[0][k] = cabsf(low) - cabsf(high);
            soft[1][k] = 2100.f / 1300 * cabsf(low) - cabsf(high);
        }

        for (int tilt = 0; tilt < DSC_TILTS; tilt++) {
            int sym[44], p0, len;
            for (int pos = -120; (len = dsc_frame(soft[tilt], bits, &pos, sym, &p0));) {     /* place 12 is the first one needed */
                long long start = from + shift + (long long)DSC_BIT * p0;
                if (start < dsc.done) continue;     /* reported with the stretch before */

                int i = 0;      /* the same call as another reading? */
                while (i < found && (calls[i].n != len || memcmp(calls[i].sym, sym, len * sizeof *sym) ||
                                     llabs(calls[i].start - start) > 3 * DSC_BIT))
                    i++;
                if (i == most) continue;
                if (i == found) {
                    calls[i].n = len;
                    calls[i].votes[0] = calls[i].votes[1] = 0;
                    calls[i].start = start;
                    memcpy(calls[i].sym, sym, len * sizeof *sym);
                    found++;
                }
                calls[i].votes[coherent]++;
                if (coherent) calls[i].hz = hz;
            }
        }
    }
    return found;
}

/* the sample at which a call that was read ends: the error check comes last, at place 19 + 2 * (n - 1) */
static long long dsc_end(const struct dsc_read *call) {
    return call->start + (20 + 2 * (call->n - 1)) * DSC_CHAR;
}

/* Reports a call that was read. */
static void dsc_report(channel *c, const struct dsc_read *call) {
    double when = seconds(c, call->start - DSC_DOTS), level = 0;
    for (long long i = call->start; i < dsc_end(call); i++)
        level += power(dsc.y[i & (DSC_RING - 1)]) / (dsc_end(call) - call->start);
    char carrier[32] = "no carrier seen";
    if (call->votes[1]) snprintf(carrier, sizeof carrier, "carrier %+ld Hz", lround(call->hz));

    printf("burst at %.4f s on channel %s (%.4f MHz)\n", when, c->name, c->hz / 1e6);
    printf("  found:  power %.1f dB over the quiet channel, %s, level %.1f dB\n",
           10 * log10((level + 1e-30) / (dsc.quiet + 1e-30)), carrier, 10 * log10(level + 1e-30));
    printf("  format: DSC, bandwidth %d kHz, FM with tones of 1300 and 2100 Hz, 1200 bits/s\n", c->khz);
    printf("  decode: audio by FM discriminator and against the carrier -> the two tones compared over each bit -> "
           "phasing sequence -> characters of 10 bits, each sent twice -> error check\n");

    if (folder) save(c, "dsc", when, (dsc_end(call) - call->start + DSC_DOTS) / (double)DSC_RATE);
    printf("  data:   read at %d of %d timings by discriminator and at %d against the carrier, %d characters, error check right\n",
           call->votes[0], DSC_TIMINGS * DSC_TILTS, call->votes[1], call->n);
    dsc_nmea(call->sym, call->n);
    dsc_call(call->sym, call->n, 1);
}

/* The gate has shut, or has been open for long: read what came through, from both kinds of audio,
   and report the calls. */
static void dsc_found(channel *c, long long now) {
    static struct dsc_read calls[8];
    static float audio[DSC_MOST];

    long long from = dsc.first - DSC_BEFORE, to = dsc.last + DSC_AFTER;
    if (to > now) to = now;
    if (to - from > DSC_MOST) from = to - DSC_MOST;
    if (from < 1) from = 1;
    int n = (int)(to - from);
    dsc_discriminator(from, n, audio);
    int found = dsc_read(audio, 0, 0, from, n, calls, 8, 0);
    double hz = dsc_coherent(from, n, audio);
    found = dsc_read(audio, 1, hz, from, n, calls, 8, found);

    /* The calls that came out the same at least twice, the earliest first. Where two readings are
       of the same call, the one that came out more often counts. */
    for (long long after = -1;;) {
        const struct dsc_read *next = NULL;
        for (int i = 0; i < found; i++) {
            const struct dsc_read *r = &calls[i];
            int votes = r->votes[0] + r->votes[1];
            if (votes < 2 || r->start <= after) continue;
            int same_call = next && llabs(r->start - next->start) < DSC_CHAR;
            if (!next || (same_call ? votes > next->votes[0] + next->votes[1] : r->start < next->start)) next = r;
        }
        if (!next) break;
        dsc_report(c, next);
        after = dsc_end(next) - 1;
        if (dsc_end(next) > dsc.done) dsc.done = dsc_end(next);
        c->found++;
        c->good++;
    }
}

/* ---- finding a call ---- */

/* One more sample of channel 70. The gate: the power of the last 50 ms against the quietest 50 ms
   of the last 5 s. It cannot see a call that comes without a step in power: one that is under way
   when the input starts, or one whose sender has kept its carrier on since the call before. */
static void dsc_sample(channel *c, cf v) {
    long long n = c->made;
    dsc.y[n & (DSC_RING - 1)] = v;
    dsc.sum += power(v);
    if ((n + 1) % DSC_PIECE) return;

    float now = dsc.sum / DSC_PIECE, quiet = now;
    for (int i = 0; i < DSC_PIECES && i < dsc.pieces; i++)
        if (dsc.piece[i] < quiet) quiet = dsc.piece[i];
    dsc.piece[dsc.pieces++ % DSC_PIECES] = now;
    dsc.sum = 0;

    if (now > DSC_GATE * quiet) {
        if (!dsc.open) {
            dsc.open = 1;
            dsc.first = n;
            dsc.quiet = quiet;
        }
        dsc.last = n;
    }

    if (dsc.open && (n - dsc.last > DSC_AFTER || n - dsc.first > DSC_LONGEST)) {
        dsc_found(c, n);
        /* if it goes on, the next stretch is read from 0.9 s back, the longest call, so that a call
           under way is whole in it */
        dsc.open = n - dsc.last <= DSC_AFTER;
        dsc.first = n - DSC_BEFORE;
    }
}

/* ================================================================================================
   Main
   ================================================================================================ */

/* what each channel in reach is tested for, and the modulation each link ID announces */
static void list_channels(const int *live, int in_reach) {
    printf("scanning %.0f kS/s around %.4f MHz, %.4f to %.4f MHz; ASM, VDE-TER and VDE-SAT by their sync words, "
           "DSC by a step in power:\n", fs / 1e3, centre / 1e6, (centre - fs / 2) / 1e6, (centre + fs / 2) / 1e6);

    for (int i = 0; i < CHANNELS; i++) {
        if (!live[i]) continue;
        if (CH[i].is_dsc) {
            printf("  channel %-8s  %.4f MHz  bandwidth %3d kHz    1200 bits/s     DSC, FM with tones of 1300 and 2100 Hz\n",
                   CH[i].name, CH[i].hz / 1e6, CH[i].khz);
            continue;
        }
        if (CH[i].is_sat) {
            printf("  channel %-8s  %.4f MHz  bandwidth %3d kHz  %6d chips/s    VDE-SAT, found only: link ID", CH[i].name,
                   CH[i].hz / 1e6, CH[i].khz, CH[i].rate);
            for (int k = 0; k < SAT_COUNT; k++)
                if (SATS[k].rate == CH[i].rate) printf("%s %s", k && SATS[k - 1].rate == CH[i].rate ? "," : "", SATS[k].id);
            printf("\n");
            continue;
        }
        printf("  channel %-8s  %.4f MHz  bandwidth %3d kHz  %6d symbols/s  link ID", CH[i].name, CH[i].hz / 1e6, CH[i].khz,
               CH[i].rate);
        for (int k = 0; k < LINK_COUNT; k++) {
            if (LINKS[k].rate != CH[i].rate) continue;
            int more = k + 1 < LINK_COUNT && LINKS[k + 1].rate == CH[i].rate;       /* another link ID of this channel follows */
            printf(" %d", LINKS[k].id);
            if (!more || strcmp(LINKS[k + 1].modulation, LINKS[k].modulation))
                printf(" %s%s", LINKS[k].modulation, more ? "," : "");
        }
        printf("\n");
    }

    if (in_reach < CHANNELS) {
        printf("  outside the file:");
        for (int i = 0; i < CHANNELS; i++)
            if (!live[i]) printf(" %s", CH[i].name);
        printf("\n");
    }
}

/* an option that has to be a number */
static double number(const char *text) {
    char *end;
    double v = strtod(text, &end);
    if (end == text || *end || !(fabs(v) < 1e12)) {
        fprintf(stderr, "not a number: %s\n", text);
        exit(1);
    }
    return v;
}

int main(int argc, char **argv) {
    const char *file = NULL;
    int unknown = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-s") && i + 1 < argc) fs = number(argv[++i]);
        else if (!strcmp(argv[i], "-c") && i + 1 < argc) {
            centre = number(argv[++i]);
            if (centre < 1e4) centre *= 1e6;        /* given in MHz */
        } else if (!strcmp(argv[i], "-f") && i + 1 < argc) format = argv[++i];
        else if (!strcmp(argv[i], "-o") && i + 1 < argc) folder = argv[++i];
        else if (file || (argv[i][0] == '-' && argv[i][1])) unknown = 1;      /* or a second file */
        else file = argv[i];
    }
    if (!format && file && strrchr(file, '.')) format = strrchr(file, '.') + 1;
    int bytes = format && !strcmp(format, "cs16") ? 2 : format && !strcmp(format, "cu8") ? 1 : 0;      /* per number */

    FILE *in = !file || !bytes || fs <= 0 || unknown ? NULL : strcmp(file, "-") ? fopen(file, "rb") : stdin;
    if (!in) {
        fprintf(stderr, "usage: vdes-scan -s <sample rate> [-c <centre frequency, 162 MHz if not given>] [-f cs16|cu8] "
                        "[-o <folder for burst IQ>] <file, or - for standard input>\n");
        return 1;
    }
    setvbuf(stdout, NULL, _IOLBF, 0);       /* a line at a time: a burst shows when it is found, also through a pipe */

    known_symbols();
    trellis();
    scrambler();
    dsc_tables();
    sat_tables();

    int live[CHANNELS], in_reach = 0;
    double wait = .1;       /* seconds after its end that a burst is reported, at most */
    for (int i = 0; i < CHANNELS; i++) {
        live[i] = setup(&CH[i]);
        in_reach += live[i];
        if (live[i] && CH[i].is_dsc) wait = .6;
    }
    if (!in_reach) {
        fprintf(stderr, "no channel lies within %.0f kS/s around %.4f MHz\n", fs / 1e3, centre / 1e6);
        return 1;
    }
    list_channels(live, in_reach);

    width = 2 * bytes;
    unsigned char *raw = need(BLOCK * width);
    cf *x = need(BLOCK * sizeof(cf));
    held = (long long)(fs * (wait + 2.5)) + BLOCK;
    if (folder) recent = need(held * width);

    /* at most 0.1 s is read at a time, so that a live input is not kept waiting for a full block */
    size_t block = fs / 10 < BLOCK ? (size_t)(fs / 10) + 1 : BLOCK;
    size_t part = 0;        /* bytes of a sample that has not come in whole yet */
    long long silence = (long long)(fs * wait);     /* fed in at the end, so that the last burst is still reported */
    for (;;) {
        size_t bytes_in = part + fread(raw + part, 1, block * width - part, in), got = bytes_in / width;
        part = bytes_in - got * width;
        if (got) {
            for (size_t i = 0, n; folder && i < got; i += n) {      /* up to where the ring wraps, then the rest */
                size_t at = (total + i) % held;
                n = got - i < held - at ? got - i : held - at;
                memcpy(recent + at * width, raw + i * width, n * width);
            }
            total += got;
            if (bytes == 1) {
                for (size_t i = 0; i < got; i++) x[i] = ((raw[2 * i] - 127.5f) + I * (raw[2 * i + 1] - 127.5f)) / 127.5f;
            } else {
                const int16_t *v = (const int16_t *)raw;
                for (size_t i = 0; i < got; i++) x[i] = (v[2 * i] + I * v[2 * i + 1]) / 32768.f;
            }
            memmove(raw, raw + got * width, part);
        } else {
            if (!silence) break;
            for (int i = 0; i < CHANNELS; i++)
                if (CH[i].ended == LLONG_MAX) CH[i].ended = CH[i].made;
            got = silence < BLOCK ? (size_t)silence : BLOCK;
            silence -= got;
            memset(x, 0, got * sizeof(cf));
        }
        for (int i = 0; i < CHANNELS; i++)
            if (live[i]) feed(&CH[i], x, (int)got);
    }

    long long found = 0, good = 0;
    for (int i = 0; i < CHANNELS; i++) {
        found += CH[i].found;
        good += CH[i].good;
    }
    if (ferror(in)) {
        fprintf(stderr, "error while reading %s\n", file);
        failed = 1;
    }
    if (part) fprintf(stderr, "the input ends with an incomplete sample: %zu bytes left out\n", part);
    fprintf(stderr, "%.1f s read, %lld bursts, %lld decoded with the checksum right\n", total / fs, found, good);
    return failed;
}
