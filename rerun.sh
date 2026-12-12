#!/bin/sh
# One-command check of l_3 <= 0.4520096 (see README.md). Needs cc (gcc/clang), curl, python3; < 6 GB memory.
set -e
cd "$(dirname "$0")"
SHA=554cd68624a71a514b69c161bb8a7fb1172fdfdf8847432cb87c79da50bfd6a6
URL=https://github.com/arhancanli/quantavane-physics-constants/releases/download/v1.0/xi55.bin
T=${THREADS:-12}
[ -f xi55.bin ] || curl -L --fail -o xi55.bin "$URL"
if command -v sha256sum >/dev/null; then GOT=$(sha256sum xi55.bin | cut -d' ' -f1); else GOT=$(shasum -a 256 xi55.bin | cut -d' ' -f1); fi
[ "$GOT" = "$SHA" ] || { echo "SHA-256 MISMATCH: $GOT"; exit 1; }
echo "SHA-256 OK $GOT"
cc -O3 -o dimer3_a code/dimer3_a.c -lm -lpthread
cc -O3 -o dimer3_b code/dimer3_b.c -lpthread
echo "== green, P=86802398578601: both must print HOLDS"
./dimer3_a 5 5 check 6 xi55.bin 86802398578601
./dimer3_b 5 5 xi55.bin 86802398578601 "$T"
echo "== red control, P=86802398483117: both must print REFUSED"
./dimer3_a 5 5 check 6 xi55.bin 86802398483117
./dimer3_b 5 5 xi55.bin 86802398483117 "$T"
python3 -c "from decimal import Decimal as D, getcontext as g; g().prec=50; print('bound ln(P/2^30)/25 =', (D(86802398578601)/D(2**30)).ln()/25)"
