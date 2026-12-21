# JUICE Doppler and delay checks, August 2024

**Check the time tags before comparing carriers.** A half-second shift changes the synthetic August 3 prediction by up to 0.403 Hz. The largest DE432s to DE440s change on that grid is 1.581 mHz. A baseline can also show a fringe rate of order 0.5 Hz from an aberration mistake. That is a different observable.

The three checks below use the observing windows in [Molera Calvés et al. (2026)](https://doi.org/10.5194/angeo-44-1501-2026). August 3 uses physical models on a uniform time grid. August 14 and 20 use digitized observations. None provides an absolute measured August 3 Doppler residual.

## August 3 · One-way vacuum frequencies

HOBART12 (Hb), KATH12M (Ke) and YARRA12M (Yg) receive a synthetic 8.4 GHz oscillator every minute from 19:00 to 21:30 UTC, including the endpoints. This samples the whole window from section 2.3, including possible calibrator scans. Both calculations use the same JUICE ORBC 101 SPK, one planetary SPK per run, and no media or station displacements.

[The independent calculation](../../tools/oracle/juice_doppler.py) calls CSPICE `spkcpo` with converged Newtonian reception (CN), adds first-order emitter and receiver clock terms, including terrestrial simultaneity, and differentiates the gravitational light time with a centered four-second span. Doppio computes the rates analytically. The calculations share ephemerides. The reference treats fixed propagated ITRF2020 sites as ITRF93 and omits higher-order terms. Agreement tests the implementations under those assumptions and cannot establish orbit accuracy.

| Doppio minus reference, 453 samples per row | RMS | Largest absolute difference |
|---|---:|---:|
| DE432s | 0.291 mHz | 0.527 mHz |
| DE440s | 0.291 mHz | 0.528 mHz |
| Change from DE432s to DE440s | 1.481 µHz | 4.912 µHz |

The last row compares the two estimates of the change. Doppio's own largest shift is 1.581 mHz. Use `doppio data fetch de432s` and `planets = "de432s"` under `[ephemeris]` to reproduce the older planetary model. DE440s remains the default.

### Integration epoch

All changes are relative to the instantaneous DE432s prediction at the nominal UTC. A positive tag shift evaluates the prediction later. A count spans equal times on either side of the nominal UTC.

| Change | Range of frequency changes | RMS |
|---|---:|---:|
| Tag +0.5 s | −0.40255 to −0.04201 Hz | 0.28008 Hz |
| Tag +1 s | −0.80508 to −0.08401 Hz | 0.56014 Hz |
| Centered 1 s count | −1.91 to +7.63 µHz | 3.57 µHz |
| Centered 60 s count | +2.16 to +9.25 mHz | 6.51 mHz |

Check whether the measured UTC marks the start, midpoint or end of the integration. Also check transmitter mode, ramp and turnaround ratio, which frequency standard defined the carrier, and whether the reported spectrum already includes fringe rotation or a removed polynomial. An unmodeled station clock rate of 10 ps/s alone contributes about 84 mHz at 8.4 GHz.

## August 3 · Baselines

[The delay check](../../tools/oracle/juice_delay.py) fixes one emission event per geocenter reception, solves the arrival at each moving site independently and differences the arrival times. The largest discrepancy from Doppio's geometric delays is 0.230 ns across 453 baseline samples. Differencing the discrepancy in time gives at most 0.202 mHz at 8.4 GHz. The reference linearizes site motion and uses first-order TT simultaneity.

A separate sensitivity test projects two geocentric rays onto the rotating array. The angle between the astrometric ray (CN) and the apparent ray (CN+S) is 18.292 to 18.307 arcsec. Each row gives CN minus CN+S for the indicated station order. Rates use +8.4 GHz times the delay derivative on the minute grid.

| Baseline | Projected delay, ns | Projected rate, Hz |
|---|---:|---:|
| Ke − Hb | +277 to +629 | +0.285 to +0.349 |
| Yg − Hb | −384 to +108 | +0.385 to +0.500 |
| Yg − Ke | −662 to −522 | +0.037 to +0.215 |

Use the time dependence and signs on all three baselines to test for a missing or repeated correction. Adding this projection to Doppio's barycentric delay would double count aberration. The projection alone cannot diagnose another correlator. [White et al. (2025), p. 61](https://arxiv.org/pdf/2509.02888#page=9) report a 251.149 ns first-scan Hb–Ke single-band delay. Even its magnitude lies outside the Ke−Hb range here. A comparison requires a common delay definition, ambiguity interval, scan epoch, correlation model and calibration history.

## August 14 and 20 · Published station traces

![Digitized topocentric carriers and RMS station differences in two withheld windows](juice.png)

[The reader](../../tools/oracle/juice_figures.py) checks the original PDFs by SHA-256, maps vector marker centers through the printed axes and keeps points inside the frames. Figures 6 and 12 yield 71,583 and 36,059 carrier markers. The horizontal grid steps are about 0.239 s and 0.079 s, the vertical steps about 0.622 Hz and 0.533 Hz. We assume a one-second cadence with midpoint tags and leave gaps empty.

The frequency step in figure 6 falls between 19:22:51 and 19:22:58 UTC depending on station. The caption gives 19:30. Figure 12 spans 19:27:56 to 19:28:04 at the step. We use the plotted steps. The largest inter-station differences of seven and eight seconds are too large for geometric light travel across Earth. As a separate check, cross-correlating post-step residuals from the lower panels over ±17 integer seconds reproduces 11 of 13 pair lags exactly, and the other two within one second. For Ke to Yg in figure 6, Pearson's r increases from 0.470 to 0.959 at +7 s. Positive lag means the second trace shows the feature later. The plots cannot tell us where in the recording, processing or plotting chain those shifts arose.

[The station comparison](../../tools/oracle/juice_passes.py) divides each observed carrier by Doppio's one-way received-to-emitted frequency ratio using DE432s, GPT3, station displacements and no ionosphere. The arbitrary 8.436 GHz scale cancels to first order. The inferred frequencies should have a common transmitter term. For simultaneous reception tags the emission times differ slightly. We use local slopes to transport each inferred frequency to the pair's mean emission epoch, then difference. This permits a check without an uplink ramp.

We fit a relative frequency offset per station and a coefficient in seconds multiplying that station's local observed frequency slope divided by the receive ratio. One frequency offset is fixed to zero. These coefficients can absorb other errors. They are unsuitable for updating station clocks. Slopes use 61 consecutive seconds and no window crosses a gap, a step or a split. The first fit stops 30 minutes before the earliest step with a 30 s guard on each side of the split. The second fit uses all data up to 30 s before the earliest step and evaluates from 30 s after the latest step. Each RMS pools matched pair-seconds. Pairs share stations and neighboring windows overlap.

| Date and held-out interval | Pair-seconds | Distinct seconds | Unadjusted | Offsets only | Offsets and slopes |
|---|---:|---:|---:|---:|---:|
| Aug 14 before step | 5,220 | 1,740 | 5.536 Hz | 1.431 Hz | 0.488 Hz |
| Aug 14 after step | 16,617 | 5,579 | 2.574 Hz | 6.094 Hz | 1.063 Hz |
| Aug 20 before step | 17,400 | 1,740 | 11.400 Hz | 5.625 Hz | 0.225 Hz |
| Aug 20 after step | 536 | 57 | 6.529 Hz | 1.119 Hz | 0.240 Hz |

The coefficients are frozen for evaluation, but local slopes still use measured data. A second post-step control assumes a constant oscillator, sets the inferred source slope to zero and uses only the model for the carrier slope. It gives 1.056 Hz and 0.241 Hz respectively. August 14 retains a substantial discrepancy. August 20 has just 57 distinct post-step seconds and limited plot precision. Neither establishes sub-Hz absolute accuracy.

The figure and statistics adapt figures 6 and 12 from [Molera Calvés et al. (2026)](https://doi.org/10.5194/angeo-44-1501-2026), © the authors, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), by digitizing, replotting and comparing them to Doppio.

## Reproduce

Run from the repository root with Python 3.11 or newer, this checkout's `vlbi` wheel, NumPy and SpiceyPy. Matplotlib is needed only for the figure. The run shown here used macOS arm64, Python 3.13, NumPy 2.5.5, SpiceyPy 8.4.0, CSPICE N0067 and Matplotlib 3.11.2. The three JSON files record kernel and Earth orientation hashes. The reader pins the journal PDF hashes in its source. Later EOP revisions can change the last digits.

~~~sh
mkdir -p juice
(
    cd juice
    naif=https://naif.jpl.nasa.gov/pub/naif/generic_kernels
    curl -fLO "$naif/lsk/naif0012.tls"
    curl -fLO "$naif/pck/gm_de440.tpc"
    curl -fLO "$naif/pck/earth_620120_260806.bpc"
    curl -fLO "$naif/spk/planets/de432s.bsp"
    curl -fLO "$naif/spk/planets/de440s.bsp"
    curl -fLO https://spiftp.esac.esa.int/data/SPICE/JUICE/kernels/spk/juice_orbc_000101_230414_310721_v01.bsp
)
doppio data fetch core
base=https://angeo.copernicus.org/articles/44/1501/2026/angeo-44-1501-2026
for n in 06 12; do
    curl -fL "$base-f$n-high-res.pdf" -o "juice/figure$n.pdf"
done

export DOPPIO_OFFLINE=1
python -m unittest discover -s tools/oracle -p 'test_juice*.py'
python tools/oracle/juice_doppler.py juice > juice/doppler.json
python tools/oracle/juice_delay.py juice > juice/delay.json
python tools/oracle/juice_passes.py juice > juice/passes.json
python tools/oracle/juice_plot.py juice juice/passes.json juice/plot.png
~~~

For the integration comparison, set `PYTHONPATH=tools/oracle` and run the following from the same directory. Outputs are tag shift in ms, count in s, then minimum, maximum and RMS in Hz.

~~~python
from pathlib import Path
import numpy as np
import juice_doppler as j

folder = Path("juice").resolve()
j.verify(folder)
ctx, _, _ = j.setup(folder, "de432s.bsp")
t = np.array(j.TIMES, dtype="datetime64[ms]")

def grid(ms, count=None):
    return np.array([
        ctx.dopplers(s, "JUICE", t + np.timedelta64(ms, "ms"), frequency=j.F, count=count)["vacuum"]
        for s in j.SITES
    ])

base = grid(0)
for ms, count in [(500, None), (1000, None), (0, 1), (0, 60)]:
    df = grid(ms, count) - base
    print(ms, count, df.min(), df.max(), np.sqrt(np.mean(df**2)))
~~~
