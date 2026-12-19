# N24L2 against SFXC

Changing only the delay tables reproduces the Cm–De lag shifts in the first correlated integration of scan No0004 on J0442-0017. With the same tables and the CPU reference correction, both correlators agree on every parallel-hand lag and weight. The largest relative L2 error across eight complex spectra was 2.54 parts per million.

![N24L2 parallel-hand results and channel residuals against SFXC](benchmarks/n24l2-sfxc.png)

## Replay the observation

Use Bash, Docker with Linux amd64 support, Python 3.9+, curl, shasum and the Rust toolchain for this checkout. Start at the checkout root. The [workshop downloader](../tools/n24l2.py) verifies the public excerpts. The source archive contains [JIVE SFXC commit 0e7d614dd091089cfa31e3cf059693fcfbb64bfb](https://code.jive.eu/JIVE/sfxc/commit/0e7d614dd091089cfa31e3cf059693fcfbb64bfb). Keep the generated tables and provenance because Earth orientation and station catalogues can change.

```bash
set -euo pipefail
cargo build --locked --release -p doppio-cli
export PATH="$(cd "${CARGO_TARGET_DIR:-target}/release" && pwd):$PATH"
run=$(mktemp -d)
python3 tools/n24l2.py "$run/raw"
cd "$run"
mkdir -p build work/calc
doppio data fetch sched-locations
doppio sfxc raw/n24l2.vix --scan No0004 --stations Cm,De --dir doppio
curl -fL https://code.jive.eu/JIVE/sfxc/archive/0e7d614d.tar.gz -o build/sfxc.tar.gz
echo "161bc1d73b78238ae225e930f8907ab2f91ce44ef31dc0326e5d88bd0c895214  build/sfxc.tar.gz" | shasum -a 256 -c -
cat >build/Dockerfile <<'DOCKER'
FROM debian:12
ENV DEBIAN_FRONTEND=noninteractive LC_ALL=C
RUN apt-get update && apt-get install --no-install-recommends -y python3 python-is-python3 python3-numpy build-essential autoconf automake libtool flex bison openmpi-bin libopenmpi-dev libfftw3-dev libgsl-dev gfortran-multilib g++-multilib qemu-user file
WORKDIR /opt
ADD sfxc.tar.gz /opt/
WORKDIR /opt/sfxc/sfxc
RUN sh compile.sh && ./configure CXX=mpicxx CXXFLAGS="-O2" && make -j6
ENV CALC_DIR=/opt/sfxc/sfxc/lib/calc10/data PATH=/opt/sfxc/sfxc/src:/opt/sfxc/sfxc/utils:/opt/sfxc/sfxc/utils/delay:$PATH
WORKDIR /work
DOCKER
docker build --platform linux/amd64 -t n24l2-sfxc:0e7d614d build
```

The [JIVE tutorial](https://jive-vlbi.github.io/sfxc_workshop_2025/sfxc-basic-tutorial.html) starts with zero clocks. Preserve both epochs in each VIX clock row. Ef sets the output bands but contributes no input samples. Correlate through 12:41:51 UTC and compare **only 12:41:47 to 12:41:49 UTC**. Stopping at 49 s let SFXC's inter-thread skew guard mark the last unread VDIF frame invalid, reducing RR and LL weights to 127,984,334 and 127,983,054. The extra integration pushes this boundary past the measurement. It runs off the ends of the excerpts and must be discarded.

```bash
python3 - <<'PY'
import json, re
from pathlib import Path
vix, n = re.subn(r'(clock_early\s*=\s*[^:]+:)\s*[^:]+(:[^:]+:)[^;]+;',
                 r'\1 0 usec \2 0 usec/sec;', Path('raw/n24l2.vix').read_text())
assert n == 14
Path('work/zero.vix').write_text(vix)
for model, directory in [('calc', '/work/calc'), ('doppio', '/doppio')]:
    ctrl = dict(start='2024y144d12h41m47s', stop='2024y144d12h41m51s', integr_time=2,
                number_channels=1024, cross_polarize=True, stations=['Cm', 'De'],
                setup_station='Ef', channels=['CH03','CH04','CH05','CH06'],
                data_sources={s: [f'file:///raw/n24l2_{s.lower()}_no0004.vdif'] for s in ['Cm','De']},
                delay_directory='file://' + directory, output_file=f'file:///work/{model}-full.cor',
                message_level=2)
    Path(f'work/{model}-full.ctrl').write_text(json.dumps(ctrl, indent=2) + '\n')
PY
docker run --rm --platform linux/amd64 --shm-size 1g -v "$PWD/raw:/raw:ro" -v "$PWD/doppio:/doppio:ro" -v "$PWD/work:/work" n24l2-sfxc:0e7d614d bash -ec '
for st in Cm De; do
  qemu-i386 "$(command -v generate_delay_model)" zero.vix "$st" "calc/N24L2_$st.del" 2024y144d12h41m47s 2024y144d12h41m49s
done
for model in calc doppio; do
  mpirun --allow-run-as-root --oversubscribe --bind-to none -np 7 sfxc "/work/$model-full.ctrl" /work/zero.vix
  python3 /opt/sfxc/sfxc/utils/print_corfile.py "$model-full.cor" > "$model-full.txt"
done'
```

The generator selects complete overlapping scans, so the two-second selection covers both integrations. The measured Doppio table hashes begin `9acf219cd4b0` and `65ac63ca5dba` for Cm and De. The corresponding CALC hashes begin `2421c8edf7aa` and `cbf1cbdf6d2e`.

## Compare complex bins

The assertions below check the observed error envelope for this replay. Inspect the input hashes and SFXC version before comparing runs across machines. Keep all 1,025 bins, including the endpoints. Frequency 0 is USB from 1626.49 MHz and frequency 1 is LSB from 1690.49 MHz. Both span 32 MHz. Use the [reference join](SFXC-OUTPUT.md) in baseband order and the [CPU correction](CORRELATOR.md). No phase, delay or gain fit is applied to the differences.

```bash
for model in calc doppio; do
  tables=doppio
  if [[ $model == calc ]]; then tables=work/calc; fi
  for hand in CH01 CH02; do
    for band in inner outer; do
      freq=0
      if [[ $band == outer ]]; then freq=1; fi
      id="$model-$hand-$band"
      doppio correlate fx raw/n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 \
        --input Cm=raw/n24l2_cm_no0004.vdif --input De=raw/n24l2_de_no0004.vdif \
        --zero-clock --seconds 2 --channels 1024 --channel "$hand" --band "$band" \
        --del-dir "$tables" --sfxc-delay-correction -o "$id.json"
      doppio correlate reference "work/$model-full.cor" "$id.json" --source J0442-0017 \
        --frequency "$freq" --per-channel -o "$id-check.json"
    done
  done
done
python3 - <<'PY'
import json, math
from pathlib import Path
files = sorted(Path('.').glob('*-check.json'))
assert len(files) == 8
for path in files:
    a, = json.loads(path.read_text())['comparisons']
    d, s = a['doppio'], a['sfxc']
    assert d['valid_samples'] == s['weight'] == 127998976 and d['lag'] == s['lag']
    x, y = [[complex(*z) for z in row['spectrum']] for row in (d, s)]
    assert len(x) == len(y) == 1025
    errors = [abs(u-v) for u, v in zip(x, y)]
    rel = math.sqrt(sum(e*e for e in errors) / sum(abs(v)**2 for v in y))
    print(path, d['lag'], d['snr'], s['snr'], rel, max(errors))
    assert rel < 3e-6 and max(errors) < 1e-7 and abs(d['snr'] - s['snr']) < 2e-5
PY
```

| Tables | Product | Lag | Doppio SNR | SFXC SNR | Relative L2 | Max bin error |
|---|---|---:|---:|---:|---:|---:|
| CALC | RR USB | +3 | 34.912547 | 34.912561 | 2.13e-6 | 7.17e-8 |
| CALC | RR LSB | +2 | 56.332753 | 56.332761 | 1.90e-6 | 3.76e-8 |
| CALC | LL USB | +2 | 29.886342 | 29.886350 | 2.22e-6 | 4.89e-8 |
| CALC | LL LSB | +1 | 30.357403 | 30.357402 | 2.05e-6 | 2.14e-8 |
| Doppio | RR USB | +2 | 37.262254 | 37.262252 | 2.14e-6 | 7.73e-8 |
| Doppio | RR LSB | +2 | 52.176902 | 52.176907 | 1.88e-6 | 2.98e-8 |
| Doppio | LL USB | +1 | 34.995654 | 34.995651 | 2.54e-6 | 8.10e-8 |
| Doppio | LL LSB | +1 | 44.839231 | 44.839236 | 2.15e-6 | 2.68e-8 |

These are new SFXC runs on the public recordings. JIVE's printed LL SNRs were 29.898475 and 30.391033. The original workshop output files were unavailable. Across the two matched runs the maximum SNR difference was 0.000014. This check covers one baseline, two parallel hands and one integration.

## What moved the peak

With Doppio tables and default FX, LL USB gave SNR 35.7464 at lag +1 and LL LSB gave 45.9616 at +1. Switching only to CALC tables moved USB to 29.9555 at +2 and LSB to 30.7565 at +1. The 256-sample correction then brought both into agreement with the new SFXC run.

At MJD 60453 plus 45,708 s, subtract the Doppio station delays from CALC, then difference Cm minus De. The residuals were −259.32472 ps at Cm and −104.16107 ps at De. Their difference of −155.16365 ps is just 0.00993 of a 15.625 ns lag, but rotates the visibility by −1.6013 rad at USB centre and +1.6325 rad at LSB centre. That changes which sample maximizes the absolute **real** inverse FFT. A one-bin peak change does not imply a one-sample clock error.

| Contribution to CALC minus Doppio | Cm minus De in ps |
|---|---:|
| Ocean loading | −129.6688 |
| Atmosphere | −24.9525 |
| Axis offset | −0.0002 |
| Remaining geometry | −0.5421 |

To isolate the terms, rebuild `utils/delay/generate_delay_model_calc.c` in separate disposable copies of the image, cumulatively setting `con.KOCEC=1`, `con.KATMC=0` and `con.KAXOC=1`. Run `make generate_delay_model` in that directory and regenerate both tables after each change. Difference successive delay columns at 45,708 s and subtract Doppio's matching terms from `doppio delay raw/n24l2.vix --scan No0004 --stations Cm,De --step 588 --json`. Use the `troposphere`, `axis_offset` and `geometric` fields separately. The plain station tables exclude ionosphere and station clocks. The Doppio run used DE440s, final EOP, SCHED positions and VMF3 with no ocean coefficients for either station. CALC 10 used its ocean file and Niell atmosphere.

| Processing with matched tables | Worst relative L2 over eight products |
|---|---:|
| Default FX, omit `--sfxc-delay-correction` in a fresh output directory | 9.55e-2 |
| 256-sample correction with sample-aligned slips (diagnostic build) | 5.335e-4 |
| Reference mode with byte-aligned slips | 2.542e-6 |

The CPU reference mode corrects the analytic voltage before the overlapping Hann FFTs. SFXC transports four two-bit samples per byte. Aligning the five Cm and four De integer shifts in the CALC run to that byte grid accounts for the remaining difference down to a few parts per million. The [clock search](CORRELATOR.md#search-for-residual-clock-delays) is a separate measurement.

The default FX and SFXC delay corrections act differently on the two-bit samples. This can decorrelate some of the noise. Across the eight products `doppio correlate reference` reports a coherence with SFXC of 0.995 to 0.998 and a mean phase difference of at most 3.1 mrad. Those aggregate values can hide errors in individual bins. Compare the complex spectra channel by channel before interpreting a residual.

`valid_samples` is the number of accepted FFT windows times the channel count, here 124,999 × 1,024. This is SFXC's weight convention. At a fixed channel count, equal weights establish an equal number of windows. Identifying which windows each correlator used requires their acceptance masks. Overlapping windows reuse recorded samples.
