# vdes-scan

Finds VDES bursts (ASM, VDE-TER and what satellites send down, VDE-SAT) and DSC calls in a recording of
the marine VHF band, says what each one is and how it has to be decoded, and decodes the ones it can.

It is research code: a place to experiment with VDES and DSC reception and to build and test ideas
that can then move into [AIS-catcher](https://github.com/jvde-github/AIS-catcher).

It is one C file without libraries. The input is raw IQ, from a file or piped in from a program such as
`rtl_sdr`.

## Build

```
cc -O3 -ffast-math -std=c99 -o vdes-scan vdes-scan.c -lm
```

This needs a C99 compiler and nothing else.

## Use

```
vdes-scan -s <sample rate> [-c <centre frequency>] [-f cs16|cu8] [-o <folder>] <file>
```

| Option | Meaning |
|---|---|
| `-s` | Sample rate of the input in samples a second. Always needed. |
| `-c` | Frequency the recording is centred on, in Hz or in MHz (`-c 156.9`). 162 MHz if left out. |
| `-f` | Sample format: `cs16` (16 bits signed, I then Q, in the byte order of the machine) or `cu8` (8 bits unsigned, as an RTL-SDR gives). Taken from the file name if left out. |
| `-o` | Folder in which every burst found is also saved as IQ, cut from the input as it came. |
| `<file>` | The recording, or `-` to read from standard input. With `-` the format has to be given with `-f`. |

Every channel that lies wholly within the recording is scanned; the others are skipped. The program
prints at the start which ones those are. The exit status is 0 when all went well and 1 when the input
could not be read or a burst could not be saved.

```
vdes-scan -s 576000 recording.cs16                      # 576 kS/s around 162 MHz
vdes-scan -s 192000 -c 157.2625 lower.cs16              # the lower VDE-TER leg
vdes-scan -s 1536000 -c 156.9 -o bursts wide.cu8        # lower leg and DSC, bursts saved to bursts/
```

### With an RTL-SDR

`rtl_sdr` writes 8-bit samples, which is the `cu8` format:

```
rtl_sdr -f 161900000 -s 1536000 - | vdes-scan -s 1536000 -c 161.9 -f cu8 -     # ASM and the upper VDE-TER leg
rtl_sdr -f 156900000 -s 1536000 - | vdes-scan -s 1536000 -c 156.9 -f cu8 -     # the lower VDE-TER leg and DSC
```

One dongle cannot cover both at once: they are 4.6 MHz apart. The centres are chosen so that no channel
sits in the middle of the recording, where these dongles have a spur. Give `rtl_sdr` a gain (`-g`) and
the frequency correction of your dongle (`-p`); carriers up to 2 kHz off are searched for VDES, which is
12 ppm at 162 MHz. **Not tried with a real dongle.**

## What it prints

One block for each burst (all three examples are generated signals):

```
burst at 0.0018 s on channel 2284 (161.8375 MHz)
  found:  sync 0.99, link ID 17 score 1.00 (alone 1.00), carrier +4 Hz, level -8.7 dB
  format: VDE-TER, bandwidth 100 kHz, modulation pi/4-QPSK, 76800 symbols/s, roll-off 0.30, needs 1.0 dB by the standard
  decode: 1877 symbols from 0.0023 s -> pi/4-QPSK, 2 bits each = 3754 bits -> descramble -> turbo 1/2 -> 1872 bits = 1840 data + 32 CRC
  data:   carrier +0.0 Hz from the whole burst, 36.0 dB per symbol, checksum right
  message: type 92 (short data, with ACK), 19 bytes, from 123456789 to 987654321, no ACK asked this time, payload 000100020077
  segment: unsigned, sequential ID 1, 2 bytes of data
  nmea:   $VEEDM,0,123456789,987654321,07L,2*3A
  message: type 93 (short data, no ACK), 32 bytes, from 123456789 to 000000000 (everyone), payload 000200100005000000000000000002010000007f
  segment: unsigned, sequential ID 2, 16 bytes of data
  content: VDE-TER status report: default bulletin board, priority 0, version 0, capability 0, VDE-TER receivers 2, VDE-SAT receivers 1, link IDs 12 13 14 15 16 18 23
  nmea:   $VEEDM,1,123456789,,00D00000000000810000Oh,4*1D
  message: 179 padding bytes
```

```
burst at 0.5000 s on channel 70 (156.5250 MHz)
  found:  power 24.2 dB over the quiet channel, carrier +0 Hz, level -7.0 dB
  format: DSC, bandwidth 25 kHz, FM with tones of 1300 and 2100 Hz, 1200 bits/s
  decode: audio by FM discriminator and against the carrier -> the two tones compared over each bit -> phasing sequence -> characters of 10 bits, each sent twice -> error check
  data:   read at 8 of 16 timings by discriminator and at 8 against the carrier, 22 characters, error check right
  nmea:   $CDDSC,20,2154235670,00,00,26,900006900006,,,,R,*2C
  message: call to one station, routine, from 215423567 to 213456789
  message: characters 120 21 34 56 78 90 100 21 54 23 56 70 100 126 90 0 6 90 0 6 117 34
```

```
burst at 0.5000 s on channel 2226 (161.9125 MHz)
  found:  first sync word 0.88, the 3 behind it 0.88, bits under the code 1.02, carrier +2996 Hz, level -16.1 dB
  format: VDE-SAT, link ID 32, bandwidth 50 kHz, BPSK spread 8 times, 4200 symbols/s, turbo 1/4: bulletin board and announcements, roll-off 0.25
  decode: sync word of 48 bits spread 8 times with a Gold code (SS0), 4 of them 531 bits apart, in a burst of 0.392 s
  data:   not decoded: bursts from satellites are only found
```

- `found` is what the detector measured, `format` what kind of burst that makes it, `decode` the steps
  that turn it into data.
- `message`, `segment` and `nmea` appear only for a burst that is decoded. Otherwise `data` says `checksum WRONG`,
  or `not decoded` for a format this program does not decode. A DSC call is printed only when it is read.
- `content` says what the data of a segment means. It appears only when the data starts as one of the
  formats of IALA recommendation R1027; see the second table below for how far each is taken apart.
- "needs ... dB by the standard" is the figure of the standard's table, not what this decoder needs.
- With `-o` a `saved` line gives the file the burst went to; its name holds the time, channel, centre
  frequency and sample rate, so the clip can be scanned again. The clip of a DSC call starts 0.7 s
  before the call, as a call is found by the step in power in front of it.
- A count of bursts found and decoded goes to standard error at the end.

### The NMEA lines

| Signal | Sentence | Standing |
|---|---|---|
| VDE-TER | `$VEEDM` | The layout of IALA guideline G1139 (edition 3, C 8.1). The guideline calls it provisional and IALA has withdrawn it; no standard sentence is public. |
| ASM | `!AIASM` | **Our own.** The official one (`ADM`, IEC PAS 63343) is not public, so its layout is not guessed. |
| DSC | `$CDDSC` | The official sentence of NMEA 0183. |

`$VEEDM` carries the data of one segment of a short data message (type 92 or 93): a number of our own
from 0 to 999, the sender, the destination (empty when it is for everyone), the data six bits to a
character, fill bits. It is one sentence however long the data is. The header of the segment and the
padding of the burst are not in it; a signature is not checked. A burst without such a message, or with
a payload that does not start with a segment header, gives no sentence: what it holds is in the `message`
lines.

`!AIASM` is laid out like `VDM`: number of fragments, fragment, sequence number, channel number, link
ID, the decoded data six bits to a character, fill bits. The data is everything that came out of the
decoder, without the CRC. `grep -o '[!$].*'` on the output gives the bare sentences.

[sentences.tsv](sentences.tsv) is a small database of sentences that were received off the air: one row a
sentence, by signal and by type within it (the VDE-TER message and what it carries, the kind of DSC call).
The sentences themselves have no field for it, so each row also gives the channel, its frequency, the
link ID and the modulation and coding the burst was decoded from.

In `$CDDSC` the address field holds the calling station. The expansion that may follow a call is not
read, so the last field is always empty and no `$CDDSE` is made.

## What is found and decoded

| Signal | Channels | Found | Decoded | Checked on real signals |
|---|---|---|---|---|
| ASM, link ID 1, 2, 3 (no error correction) | ASM 1 (161.950), ASM 2 (162.000) | yes | no | no |
| ASM, link ID 5, 6, 7 (turbo 3/4) | ASM 1, ASM 2 | yes | yes | no |
| ASM, link ID 48 (kept for later use, same burst as 5) | ASM 1, ASM 2 | yes | no | no |
| VDE-TER 25 kHz, link ID 11 (pi/4-QPSK) | 2024, 2084, 2025, 2085 and 1024, 1084, 1025, 1085 | yes | yes | no |
| VDE-TER 25 kHz, link ID 12, 13 (8-PSK, 16-QAM) | the same | yes | no | no |
| VDE-TER 50 kHz, link ID 14, 15, 16 | 2224, 2225 and 1224, 1225 | yes | no | no |
| VDE-TER 100 kHz, link ID 17 (pi/4-QPSK) | 2284 (161.8375) and 1284 (157.2375) | yes | yes | **yes, on 2284** |
| VDE-TER 100 kHz, link ID 18, 19 (8-PSK, 16-QAM) | the same | yes | no | no |
| VDE-TER, link ID 35, 36 (25 kHz) and 37, 38 (100 kHz): kept for radio navigation | the same as 11, 12 and 17, 18 | yes | nothing to decode | no |
| VDE-SAT 50 kHz, link ID 32 (bulletin board) and 25: BPSK spread 8 times | 2226 (161.9125) and 1226 (157.3125) | yes | no | no |
| VDE-SAT 50 kHz, link ID 26, 27, 34 (pi/4-QPSK, 8-PSK) and 33 (BPSK) | the same | yes | no | no |
| VDE-SAT 100 kHz, link ID 28, 41 | 161.8375 and 157.2375 | yes | no | no |
| VDE-SAT 150 kHz, link ID 29, 42 | 161.8625 and 157.2625 | yes | no | no |
| DSC | 70 (156.525) | yes | yes | **yes** |

"No" in the last column means the result rests on bursts we generated ourselves from the standard. A
mistake in our reading of the standard would be in the generator and in the decoder alike, and would
not show.

A burst from a satellite carries no link ID. It is found by its sync word, which comes back at a fixed
distance all through the burst, and that distance tells the formats apart. Link ID 26 and 27 look the
same that way, and so do 28 and 41, and 29 and 42. A satellite's motion puts its carrier up to 4 kHz
off; the detector does not mind where the carrier is, and the `found` line says where it was.

Not looked for at all: what ships send up to a satellite (ASM-SAT and the other leg of VDE-SAT) and AIS
itself.

A decoded VDE-TER burst is bytes, and "decoded" above says no more than that their checksum is right.
What the bytes hold is taken apart level by level:

| Level | What | Taken apart | Checked on real signals |
|---|---|---|---|
| Message (M.2092-2, A4-4.9) | type 93, short data without acknowledgement | yes | **yes** |
| Message | type 92, short data with acknowledgement | yes | no |
| Message | the other types: media access control, resource allocation, ACK/NACK, bulletin board, data in fragments, resource request | no: named, content printed as it is | no |
| Segment of a short data message (A4-4.29) | unsigned | yes | **yes** |
| Segment | signed | yes, but the signature is not checked | no |
| Content of a segment (IALA R1027) | VDE-TER status report | yes | **yes** |
| Content | the other formats of R1027: certificate request and report, encapsulated AIS and ASM message, text, application acknowledgement, AtoN report | no: named only | no |
| Content | anything else | no | no |

Off the air we have received one kind of message only, from one coast station: a type 93 to everyone
with one unsigned segment that holds a VDE-TER status report. Every "yes" in the last column is that
message.

## Known limits

- Only link ID 17 and DSC are proven on real signals, and of link ID 17 one kind of message only (see
  the second table above).
- Uncoded ASM (link ID 1 to 3), 8-PSK, 16-QAM and the 50 kHz formats are found but not decoded.
- VDE-SAT is found only, and no satellite has been received: the detector is proven on generated
  bursts alone. It looks on the six channels of the standard's default plan (table 64); a satellite may
  name others on its bulletin board. Of generated bursts all with link ID 32 and 25 are found from
  42 dBHz and all of the other formats from 48 to 50 dBHz; the error correction of most formats would
  still read bursts 5 to 10 dB weaker than that. A burst whose first sync words are too weak is
  reported late, by a whole number of sync word distances.
- The six satellite channels add about half to the running time.
- The VDES detector does not look for a second burst while one is under way on the same channel.
- VDE-TER messages other than types 92 and 93 are named and their content printed, but not taken apart.
- DSC is found by a step in the power on channel 70. A call that comes without one is not seen: one
  that is under way when the input starts, or one whose sender kept its carrier on since the call before.
- DSC: a call whose bit clock is 2000 ppm off is read about half the time; at 300 ppm all are read.
  More is accepted than the call tables of M.493 allow (a routine call to all ships, say).
- Read from a pipe, a DSC call is reported about half a second after it ends.

## Licence

GNU General Public License, version 3 or later; see `LICENSE`. There is no warranty.
