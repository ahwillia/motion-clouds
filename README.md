# motion-clouds

A three-image odd-one-out task with drifting random textures ("motion clouds"), for measuring discrimination
thresholds in the plane of **speed × spatial frequency**.

The stimuli follow Vacher, Meso, Perrinet & Peyré (2015), *Biologically inspired dynamic textures for probing
motion perception* ([arXiv:1511.02705](https://arxiv.org/abs/1511.02705)). Their experiment compared the speeds
of two motion clouds that differed in spatial frequency, and found that higher spatial frequencies look slightly
faster. Here the same two variables span a plane, and the thresholds around each point of it are measured in
every direction.

The task itself is the [oddity](https://github.com/ahwillia/oddity) core, loaded at a fixed version (`v0.6.2`).
This repository holds only the stimuli (`stimulus.js`) and the page that starts
the task (`index.html`).

## The stimuli

![Five points of the space: one frame, and a slice along the direction of motion against time](figures/space.png)

*Top: one frame at the four corners and the centre of the space. Bottom: a slice along the direction of motion
against time; steeper streaks are slower.*

Each image is a 128 × 128 movie in a circular window: 64 frames at 60 per second, which repeat seamlessly. It
is a Gaussian random texture whose power spectrum, at spatial frequency **f** (cycles per image) and temporal
frequency τ (Hz), is

    S(f, τ) = P_Z(|f|) · P_Θ(∠f) / |f|²  ×  h((τ + v·f) / a(f)),      h(u) = (1 + u²)⁻²

- **P_Z:** log-normal in spatial frequency, 1 octave wide, with its peak at the point's spatial frequency.
- **P_Θ:** von Mises in orientation (σ_Θ = π/12). The bars are at right angles to the motion, as in the paper.
- **h:** the temporal spectrum of the paper's stochastic equation, centred on the frequencies of a texture
  translating at velocity **v**. Its width a(f) = |f| / (2π t\* z) gives the component at the peak frequency z a
  lifetime of t\* = 0.2 s, at every point of the space.
- **Mean and contrast:** mean luminance 0.5 of display white (also the background), RMS contrast 0.2.

| axis | meaning | range |
|---|---|---|
| x | speed = 0.4 · 2^x image widths per second | 0.2 to 0.8 (26 to 102 image pixels per second) |
| y | spatial frequency = 8 · 2^y cycles per image | 4 to 16 |

Each movie has its own random texture. The start screen sets how the **direction of motion** is chosen:

| setting | direction |
|---|---|
| `per_trial` (default) | one random direction per trial, shared by the three images |
| `per_image` | a different random direction for each of the three images |
| `rightwards` | always rightwards |

**What to look for.** Temporal frequency is speed × spatial frequency, so it is constant along the lines
x + y = constant. An observer who judges flicker rate cannot tell points on such a line apart, and their
threshold ellipses would be stretched along it. The paper's bias (finer textures look faster) would stretch
them the same way.

**Units and calibration.** Speed and spatial frequency are in image units, because the browser doesn't know the
screen size or the viewing distance. Degrees follow from those: at the default scale an image is 512 device
pixels wide (each image pixel is shown as 4 × 4 device pixels, and neighbouring images are 128 device pixels
apart), and `stimulus_ref` and `stimulus_probe` in the data give each point in image units. Luminance uses
a nominal gamma of 2.2. The same RMS contrast is not the same visibility at every spatial frequency.

## Running a session

Open `index.html` in Chrome (an internet connection is needed to fetch the core). Enter a subject ID and press
Start. Answer with the up, left or right arrow key, or by clicking. The movies play for 1 second. Download the
data at the end.

Settings can go in the address, for example `index.html?direction=per_image&trials=30`.

The movies have 60 frames per second and are smooth on a display that refreshes at 60 Hz or a multiple of it
(120, 240). On other displays the task still runs at the right speed but the motion is uneven, and the data file
gets a `frame_rate_mismatch` warning. Trials on which a movie frame was never shown are flagged
`skipped_frames`.

**If an image looks wrong:** add `debug=1` to the address. The images then stay up until you answer, with no pause
between trials, and pressing **C** before answering saves a PNG of what the three canvases hold and says whether
it is what the code computed. Debug sessions are not data.

## Changing the stimuli

After any change to the movies, update `version` in `stimulus.js`, open `index.html?check=1`, and paste the
fingerprints it lists into `fingerprints`. The fingerprints were made in Chrome. The movies are built from
cosines, exponentials and logarithms, whose last digits can differ between browsers, so a different fingerprint
only gives a warning here (`fingerprint_mismatch: "warn"`); it is saved in the session header.

## Data

One JSONL file per session, in the format described in the
[oddity README](https://github.com/ahwillia/oddity#data). `ref_xy` and `probe_xy` are the box coordinates
(x, y). Each trial's `context` holds the three noise seeds and directions, so every movie can be made again
from the data file, and `movie` counts the frames shown and skipped. Pool sessions only when the stimulus
version, `condition` and fingerprint agree.
