# Heart rate and breathing from ECG and PPG: how far can a wearable go?

Smartwatches measure the pulse with light (PPG) instead of electrodes (ECG). This project takes one recording with an ECG, a finger PPG and a respiration belt, recorded at the same time, and checks two things: does the PPG give the same heart rate as the ECG, beat by beat, and can breathing rate be read from the ECG alone?

![ECG, PPG and respiration belt, 10 seconds](figures/vitals_1_signals.png)

## Results

**Pulse arrival time.** The pulse reaches the finger 433 ± 16 ms after the R peak (428 paired beats).

**Heart rate, PPG vs ECG.** 424 consecutive beat intervals compared.

| Measure | Value |
| --- | --- |
| Mean difference (PPG − ECG) | −0.06 bpm |
| 95% limits of agreement | −5.3 to +5.2 bpm |
| Intervals differing by more than 10 bpm | 8 of 424 |
| Largest difference between 30 s averages | 2.1 bpm |

Beat by beat, the two disagree by up to ±5 bpm, mostly because the pulse travel time changes a little from beat to beat. Averaged over 30 seconds, they agree within about 2 bpm, which is what a heart-rate display needs.

![Beat-to-beat heart rate and Bland–Altman plot](figures/vitals_2_heart_rate_agreement.png)

**Breathing from the ECG.** Breathing changes the ECG in two ways: the R peaks get taller and shorter as the chest moves, and the heart speeds up when breathing in (respiratory sinus arrhythmia). Breathing rate estimated in 60 s windows, compared with the belt (mean 15.3 breaths/min):

| ECG-derived signal | Mean absolute error | Windows within 2 breaths/min |
| --- | --- | --- |
| R-peak amplitude | 2.19 breaths/min | 58% |
| RR intervals | 2.29 breaths/min | 67% |

Both follow the belt when breathing is steady and fail when it becomes irregular (minutes 1.5–2.3 and 3.5–4.2). Neither is reliable enough on its own.

![Breathing from the belt and from the ECG](figures/vitals_3_breathing.png)

## Method

- R peaks with NeuroKit2, extra peaks closer than 60% of the median interval removed
- PPG systolic peaks with NeuroKit2, each paired with the R peak 100–600 ms before it
- Heart rate compared only where both the R peaks and the pulses are consecutive
- Breathing signals resampled to 4 Hz, band-pass 0.1–0.5 Hz, rate from the spectral peak in 60 s windows every 10 s

## Run it

```bash
pip install -r requirements.txt
python vitals.py
```

The data comes with NeuroKit2 (`nk.data("bio_resting_5min_100hz")`), so nothing else needs downloading.

## Data

NeuroKit2 example dataset `bio_resting_5min_100hz`: one person at rest, 5 minutes, ECG, PPG and respiration belt at 100 Hz. Makowski D et al., NeuroKit2: A Python toolbox for neurophysiological signal processing, Behavior Research Methods 53:1689–1696 (2021).

## Limitations

One person, five minutes, at rest, 100 Hz sampling (10 ms resolution for pulse arrival time). Movement, the main problem for real wearables, is not tested.

## Next steps

- [ ] Repeat on a dataset with movement (for example PPG-DaLiA)
- [ ] Combine the two ECG breathing signals and the PPG amplitude into one estimate
- [ ] Track pulse arrival time as a cuffless blood pressure surrogate

## Licence

Code under the MIT licence. See [LICENSE](LICENSE).
