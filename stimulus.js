// Motion clouds: drifting random textures, as in Vacher, Meso, Perrinet & Peyré (2015), "Biologically inspired
// dynamic textures for probing motion perception" (arXiv:1511.02705).
//
// A motion cloud is a stationary Gaussian random movie whose power spectrum, at spatial frequency f (a vector, in
// cycles per image) and temporal frequency tau (Hz), is
//
//     S(f, tau) = P_Z(|f|) P_Theta(angle f) / |f|^2  x  h((tau + <v0, f>) / a(f)),       h(u) = (1 + u^2)^-2
//
//   P_Z      log-normal around the central spatial frequency z0, with bandwidth B_Z octaves (full width at half
//            height);
//   P_Theta  von Mises around the direction of motion, exp(cos(2 (theta - theta0)) / (4 sigma_Theta^2)): the
//            texture's bars are at right angles to its motion, as in the paper's experiment;
//   h        the temporal spectrum of the paper's critically damped stochastic equation (its Proposition 4),
//            centred on the plane tau = -<v0, f> of a texture translating at velocity v0, with half-width
//            a(f) = |f| / (2 pi t* z0): the component at z0 loses its correlation over the time t*.
//
// The space: x = log2(speed / SPEED), y = log2(spatial frequency / SF), each from -1 to 1 (a factor of 4).
// Speed is in image widths per second and spatial frequency in cycles per image: degrees depend on the screen
// and the viewing distance, which the browser does not know.
//
// Each movie is periodic in time (FRAMES frames at 60 per second) and is made directly from its spectrum: every
// frequency gets an independent complex Gaussian coefficient, and the movie is the real part of the inverse
// Fourier transform. (Only the spatial frequencies on the side the texture moves towards are used: the others
// would add nothing to the real part but an independent copy with the same spectrum.) Its direction of motion and its noise seed come from trial().
(function () {
  const N = 128, FRAMES = 64, FPS = 60;
  const SPEED = 0.4;              // image widths per second at x = 0
  const SF = 8;                   // cycles per image at y = 0
  const B_Z = 1.0;                // spatial-frequency bandwidth, octaves
  const SIGMA_THETA = Math.PI / 12;
  const T_STAR = 0.2;             // s
  const MEAN = 0.5, CONTRAST = 0.2;   // linear light: mean luminance and RMS contrast (SD / mean)
  const CUT = 1e-2;               // spatial frequencies with amplitude below CUT x the largest are left out
  const REACH = 6;                // temporal frequencies further than REACH half-widths from the drift frequency
                                  // are left out (0.3% of the power)

  const speedOf = x => SPEED * 2 ** x, sfOf = y => SF * 2 ** y;

  // ---- random numbers: a seeded stream of standard normal values ----
  function normals(seed) {
    let a = seed >>> 0, spare = null;
    const unif = () => {
      a = (a + 0x6D2B79F5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return (((t ^ (t >>> 14)) >>> 0) + 0.5) / 4294967296;
    };
    return () => {
      if (spare !== null) { const s = spare; spare = null; return s; }
      const r = Math.sqrt(-2 * Math.log(unif())), p = 2 * Math.PI * unif();
      spare = r * Math.sin(p);
      return r * Math.cos(p);
    };
  }

  // ---- in-place inverse FFT (unnormalized) of N x N complex data ----
  const BITS = Math.log2(N), REV = new Uint16Array(N), COS = new Float64Array(N / 2), SIN = new Float64Array(N / 2);
  for (let i = 0; i < N; i++) { let r = 0; for (let b = 0; b < BITS; b++) if (i & (1 << b)) r |= 1 << (BITS - 1 - b); REV[i] = r; }
  for (let i = 0; i < N / 2; i++) { COS[i] = Math.cos(2 * Math.PI * i / N); SIN[i] = Math.sin(2 * Math.PI * i / N); }
  function ifft1(re, im, off, stride) {
    for (let i = 0; i < N; i++) {
      const j = REV[i];
      if (j > i) {
        const a = off + i * stride, b = off + j * stride;
        let t = re[a]; re[a] = re[b]; re[b] = t;
        t = im[a]; im[a] = im[b]; im[b] = t;
      }
    }
    for (let len = 2; len <= N; len <<= 1) {
      const half = len >> 1, step = N / len;
      for (let s = 0; s < N; s += len) for (let k = 0; k < half; k++) {
        const wr = COS[k * step], wi = SIN[k * step];
        const a = off + (s + k) * stride, b = a + half * stride;
        const xr = re[b] * wr - im[b] * wi, xi = re[b] * wi + im[b] * wr;
        re[b] = re[a] - xr; im[b] = im[a] - xi; re[a] += xr; im[a] += xi;
      }
    }
  }
  function ifft2(re, im, rows) {                 // rows[r] = 0: row r is all zeros and is skipped
    for (let r = 0; r < N; r++) if (rows[r]) ifft1(re, im, r * N, 1);
    for (let c = 0; c < N; c++) ifft1(re, im, c, N);
  }
  const TCOS = new Float64Array(FRAMES), TSIN = new Float64Array(FRAMES);
  for (let i = 0; i < FRAMES; i++) { TCOS[i] = Math.cos(2 * Math.PI * i / FRAMES); TSIN[i] = Math.sin(2 * Math.PI * i / FRAMES); }

  // ---- the movie ----
  // speed (image widths / s), sf (cycles / image), direction (radians, anticlockwise from rightwards on the
  // screen), seed. Returns FRAMES frames of linear light.
  function movie(speed, sf, direction, seed) {
    const normal = normals(seed);
    const lnVar = Math.log(2) * B_Z * B_Z / 8;                 // = ln(1 + sigma_Z^2): the paper's appendix B.4
    const z0 = sf * Math.exp(lnVar);                           // P_Z has its mode at sf
    // image rows run downwards, so a direction that is anticlockwise on the screen has a negative row component
    const vx = speed * Math.cos(direction), vy = -speed * Math.sin(direction);
    const period = FRAMES / FPS, kappa = 1 / (4 * SIGMA_THETA * SIGMA_THETA);
    // active spatial frequencies and their amplitudes
    const idx = [], amp = [], fxs = [], fys = [];
    let top = 0;
    for (let r = 0; r < N; r++) for (let c = 0; c < N; c++) {
      const fy = r < N / 2 ? r : r - N, fx = c < N / 2 ? c : c - N, f = Math.hypot(fx, fy);
      if (f === 0 || f >= N / 2) continue;
      if (fx * Math.cos(direction) - fy * Math.sin(direction) <= 0) continue;
      const lz = Math.log(f / z0), th = Math.atan2(-fy, fx) - direction;
      const p = (z0 / f) * Math.exp(-lz * lz / (2 * lnVar)) * Math.exp(kappa * (Math.cos(2 * th) - 1)) / (f * f);
      const a = Math.sqrt(p);
      idx.push(r * N + c); amp.push(a); fxs.push(fx); fys.push(fy);
      if (a > top) top = a;
    }
    // coefficients: for each active spatial frequency, a few temporal bins around its drift frequency
    const act = [], bins = [], cre = [], cim = [], start = [], rows = new Uint8Array(N);
    let power = 0;
    for (let i = 0; i < idx.length; i++) {
      if (amp[i] < CUT * top) continue;
      const f = Math.hypot(fxs[i], fys[i]), a = f / (2 * Math.PI * T_STAR * sf);       // half-width, Hz
      const centre = -(vx * fxs[i] + vy * fys[i]);                                     // drift frequency, Hz
      const reach = REACH * a;
      const lo = Math.ceil((centre - reach) * period), hi = Math.floor((centre + reach) * period);
      act.push(idx[i]); start.push(bins.length); rows[idx[i] >> BITS] = 1;
      for (let k = lo; k <= hi; k++) {
        const u = (k / period - centre) / a, e = amp[i] / (1 + u * u);                 // sqrt(h) = 1 / (1 + u^2)
        bins.push(((k % FRAMES) + FRAMES) % FRAMES); cre.push(e * normal()); cim.push(e * normal());
        power += e * e;
      }
    }
    start.push(bins.length);
    const scale = MEAN * CONTRAST / Math.sqrt(power);
    const re = new Float64Array(N * N), im = new Float64Array(N * N), frames = [];
    let clipped = 0;
    for (let t = 0; t < FRAMES; t++) {
      re.fill(0); im.fill(0);
      for (let i = 0; i < act.length; i++) {
        let sr = 0, si = 0;
        for (let j = start[i]; j < start[i + 1]; j++) {
          const q = (bins[j] * t) % FRAMES;
          sr += cre[j] * TCOS[q] - cim[j] * TSIN[q]; si += cre[j] * TSIN[q] + cim[j] * TCOS[q];
        }
        re[act[i]] = sr; im[act[i]] = si;
      }
      ifft2(re, im, rows);
      const lum = new Float32Array(N * N);
      for (let p = 0; p < N * N; p++) {
        let L = MEAN + scale * re[p];
        if (L < 0) { L = 0; clipped++; } else if (L > 1) { L = 1; clipped++; }
        lum[p] = L;
      }
      frames.push({ lum });
    }
    return { frames, clipped: clipped / (FRAMES * N * N), n_frequencies: act.length, n_coefficients: bins.length };
  }

  const DIRECTIONS = {
    per_trial: "one random direction per trial, shared by the three images",
    per_image: "a different random direction for each image",
    rightwards: "always rightwards",
  };

  window.STIMULUS = {
    name: "motion-clouds",
    version: "motion-clouds-1",
    title: "Motion-cloud odd-one-out",
    size: N,
    axes: ["log2_speed", "log2_spatial_frequency"],
    config: {
      gamma: 2.2, background: MEAN, aperture: "circle", aperture_edge_px: 8,
      // 1 image pixel = 4 x 4 device pixels, so an image is 512 device pixels wide, with 128 between neighbours
      // (256 and 64 CSS pixels on a high-density display). On a display with one device pixel per CSS pixel the
      // three images need a window about 1250 pixels high: use display_scale 3 there.
      display_scale: 4, gap_px: 128,
      interleaved: { alpha: 0.3 },
      // The movies are made with cos, exp and log, whose last digits may differ between browsers, so a fingerprint
      // that differs from the one below (made in Chrome) only warns.
      fingerprint_mismatch: "warn",
    },
    options: [{
      id: "direction", label: "Direction of motion", value: "per_trial",
      choices: Object.keys(DIRECTIONS).map(k => [k, k.replace("_", " ")]),
    }],
    condition: opt => `direction=${opt.direction} | speed=${SPEED}x2^x | sf=${SF}x2^y | B_Z=${B_Z} | t*=${T_STAR}`,
    instructions: opt => "You will see three patches of moving texture. Two are the same kind and one is different: it "
      + "moves faster or slower, or its pattern is finer or coarser. The patches never match exactly"
      + (opt.direction === "per_image" ? ", and they move in different directions" : opt.direction === "per_trial"
        ? "; all three move in the same direction, which changes from trial to trial" : "") + ". Pick the odd one out.",
    // The randomness of a trial: each image's noise seed and direction of motion (radians).
    trial(opt, rng) {
      const shared = 2 * Math.PI * rng.rand();
      return {
        seeds: [0, 1, 2].map(() => rng.randint(4294967296)),
        directions: [0, 1, 2].map(() => (opt.direction === "rightwards" ? 0 : opt.direction === "per_trial" ? shared : 2 * Math.PI * rng.rand())),
      };
    },
    image(xy, k, context) {
      const speed = speedOf(xy[0]), sf = sfOf(xy[1]), direction = context.directions[k], seed = context.seeds[k];
      const m = movie(speed, sf, direction, seed);
      return {
        frames: m.frames, frame_ms: 1000 / FPS,
        log: { speed, spatial_frequency: sf, direction_deg: direction * 180 / Math.PI, seed, clipped: m.clipped },
      };
    },
    describe: xy => ({
      speed_image_widths_per_s: speedOf(xy[0]), speed_image_px_per_s: N * speedOf(xy[0]),
      spatial_frequency_cycles_per_image: sfOf(xy[1]),
      temporal_frequency_hz: speedOf(xy[0]) * sfOf(xy[1]),
    }),
    info: opt => ({
      size: N, frames: FRAMES, frames_per_s: FPS, speed_at_0: SPEED, spatial_frequency_at_0: SF, bandwidth_octaves: B_Z,
      sigma_theta: SIGMA_THETA, t_star_s: T_STAR, mean: MEAN, rms_contrast: CONTRAST, direction: DIRECTIONS[opt.direction],
    }),
    fingerprints: {
      "direction=per_image | speed=0.4x2^x | sf=8x2^y | B_Z=1 | t*=0.2": "aded235ece3a1808",
      "direction=per_trial | speed=0.4x2^x | sf=8x2^y | B_Z=1 | t*=0.2": "9cbde2c92a6c1591",
      "direction=rightwards | speed=0.4x2^x | sf=8x2^y | B_Z=1 | t*=0.2": "9fd64094e8364878",
    },
    movie,                         // for tests and figures
  };
})();
