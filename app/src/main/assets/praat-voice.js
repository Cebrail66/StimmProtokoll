/*
  praat-voice.js
  CPPS and HNR exactly as Praat computes them, ported from the Praat source code
  (Praat 6.4, https://github.com/praat/praat, GPL v3 or later; this port is under the same licence).

    CPPS: Sound > To PowerCepstrogram: 60, 0.002, 5000, 50
          PowerCepstrogram > Get CPPS: yes, 0.02, 0.0005, 60, 330, 0.05, Parabolic, 0.001, 0, Straight, Robust
          (LPC/Sound_to_PowerCepstrogram.cpp, LPC/PowerCepstrogram.cpp, LPC/PowerCepstrum.cpp)
    HNR:  Sound > To Harmonicity (cc): 0.01, 75, 0.1, 1.0  > Get mean: 0, 0
          (fon/Sound_to_Harmonicity.cpp, fon/Sound_to_Pitch.cpp, fon/Pitch.cpp)

  Arrays are 1-based (index 0 unused) to stay line-by-line comparable with Praat.
  A sound is {z: Float64Array(nx+1), nx, dx, x1, xmin, xmax}.
*/
(function (root) {
'use strict';

const PI = Math.PI;
const EPS = Number.EPSILON / 2; // LAPACK dlamch('Epsilon'), as Praat's NUMfpp->eps
const ifloor = Math.floor;
const iround = x => Math.floor(x + 0.5); // Melder_iround_tieUp
const pow2up = n => { let p = 1; while (p < n) p *= 2; return p; };

/* ---------------- FFT (complex, radix 2, in place, 0-based) ---------------- */
const twiddleCache = new Map();
function fft(re, im, inverse) {
  const n = re.length;
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
  }
  let tw = twiddleCache.get(n);
  if (!tw) {
    tw = { c: new Float64Array(n / 2), s: new Float64Array(n / 2) };
    for (let k = 0; k < n / 2; k++) { tw.c[k] = Math.cos(2 * PI * k / n); tw.s[k] = Math.sin(2 * PI * k / n); }
    twiddleCache.set(n, tw);
  }
  const sign = inverse ? 1 : -1;
  for (let len = 2; len <= n; len <<= 1) {
    const half = len >> 1, step = n / len;
    for (let i = 0; i < n; i += len) {
      for (let k = 0; k < half; k++) {
        const wr = tw.c[k * step], wi = sign * tw.s[k * step];
        const p = i + k, q = p + half;
        const tr = re[q] * wr - im[q] * wi, ti = re[q] * wi + im[q] * wr;
        re[q] = re[p] - tr; im[q] = im[p] - ti;
        re[p] += tr; im[p] += ti;
      }
    }
  }
}

/* ---------------- NUM_interpolate_sinc (melder/NUMinterpol.cpp) ---------------- */
function interpolateSinc(y, size, x, maxDepth) {
  const midleft = ifloor(x), midright = midleft + 1;
  if (size < 1) return NaN;
  if (x < 1) return y[1];
  if (x > size) return y[size];
  if (x === midleft) return y[midleft];
  maxDepth = Math.min(maxDepth, midright - 1, size - midleft);
  if (maxDepth <= 0) return y[iround(x)];
  if (maxDepth === 1) return y[midleft] + (x - midleft) * (y[midright] - y[midleft]);
  if (maxDepth === 2) {
    const yl = y[midleft], yr = y[midright];
    const dyl = 0.5 * (yr - y[midleft - 1]), dyr = 0.5 * (y[midright + 1] - yl);
    const fil = x - midleft, fir = midright - x;
    return yl * fir + yr * fil - fil * fir * (0.5 * (dyr - dyl) + (fil - 0.5) * (dyl + dyr - 2 * (yr - yl)));
  }
  const left = midright - maxDepth, right = midleft + maxDepth;
  let result = 0.0;
  const depth = maxDepth + 0.5;
  const step = PI / depth, sinStep = Math.sin(step), cosStep = Math.cos(step);
  {
    let phase = PI * (x - midleft), halfSin = 0.5 * Math.sin(phase);
    const w = phase / depth;
    let sinW = Math.sin(w), cosW = Math.cos(w);
    for (let ix = midleft; ix >= left; ix--) {
      result += y[ix] * (halfSin / phase * (1.0 + cosW));
      phase += PI; halfSin = -halfSin;
      const ns = cosW * sinStep + sinW * cosStep, nc = cosW * cosStep - sinW * sinStep;
      sinW = ns; cosW = nc;
    }
  }
  {
    let phase = PI * (midright - x), halfSin = 0.5 * Math.sin(phase);
    const w = phase / depth;
    let sinW = Math.sin(w), cosW = Math.cos(w);
    for (let ix = midright; ix <= right; ix++) {
      result += y[ix] * (halfSin / phase * (1.0 + cosW));
      phase += PI; halfSin = -halfSin;
      const ns = cosW * sinStep + sinW * cosStep, nc = cosW * cosStep - sinW * sinStep;
      sinW = ns; cosW = nc;
    }
  }
  return result;
}

/* ---------------- NUMminimize_brent (dwsys/NUM2.cpp) ---------------- */
function minimizeBrent(f, a, b, tol) {
  const golden = 1 - 0.6180339887498948482045868343656381177203;
  const sqrtEps = Math.sqrt(EPS);
  let v = a + golden * (b - a), fv = f(v), x = v, w = v, fx = fv, fw = fv;
  for (let iter = 1; iter <= 60; iter++) {
    const middle = (a + b) / 2.0;
    const tolAct = sqrtEps * Math.abs(x) + tol / 3.0;
    const range = b - a;
    if (Math.abs(x - middle) + range / 2.0 <= 2.0 * tolAct) return { x, fx };
    let newStep = golden * (x < middle ? b - x : a - x);
    if (Math.abs(x - w) >= tolAct) {
      const t = (x - w) * (fx - fv);
      let q = (x - v) * (fx - fw);
      let p = (x - v) * q - (x - w) * t;
      q = 2.0 * (q - t);
      if (q > 0.0) p = -p; else q = -q;
      if (Math.abs(p) < Math.abs(newStep * q) && p > q * (a - x + 2.0 * tolAct) && p < q * (b - x - 2.0 * tolAct))
        newStep = p / q;
    }
    if (Math.abs(newStep) < tolAct) newStep = newStep > 0.0 ? tolAct : -tolAct;
    const t = x + newStep, ft = f(t);
    if (ft <= fx) {
      if (t < x) b = x; else a = x;
      v = w; w = x; x = t; fv = fw; fw = fx; fx = ft;
    } else {
      if (t < x) a = t; else b = t;
      if (ft <= fw || w === x) { v = w; w = t; fv = fw; fw = ft; }
      else if (ft <= fv || v === x || v === w) { v = t; fv = ft; }
    }
  }
  return { x, fx };
}

/* NUMimproveMaximum: depth 1 = parabolic, 4 = sinc700 */
function improveMaximum(y, size, ixmid, depth) {
  if (ixmid <= 1) return { x: 1, y: y[1] };
  if (ixmid >= size) return { x: size, y: y[size] };
  if (depth <= 0) return { x: ixmid, y: y[ixmid] };
  if (depth === 1) {
    const dy = 0.5 * (y[ixmid + 1] - y[ixmid - 1]);
    const d2y = (y[ixmid] - y[ixmid - 1]) + (y[ixmid] - y[ixmid + 1]);
    return { x: ixmid + dy / d2y, y: y[ixmid] + 0.5 * dy * dy / d2y };
  }
  const valueDepth = depth === 2 ? 2 : depth === 3 ? 70 : 700;
  const r = minimizeBrent(xx => -interpolateSinc(y, size, xx, valueDepth), ixmid - 1, ixmid + 1, 1e-10);
  return { x: r.x, y: -r.fx };
}

/* ---------------- Sound helpers ---------------- */
function makeSound(samples, samplingFrequency) {
  const nx = samples.length, dx = 1 / samplingFrequency;
  const z = new Float64Array(nx + 1);
  for (let i = 0; i < nx; i++) z[i + 1] = samples[i];
  return { z, nx, dx, x1: 0.5 * dx, xmin: 0, xmax: nx * dx };
}

function shortTermAnalysis(s, windowDuration, timeStep) {
  const myDuration = s.dx * s.nx;
  if (windowDuration > myDuration) throw new Error('Sound shorter than window length.');
  const nFrames = ifloor((myDuration - windowDuration) / timeStep) + 1;
  const ourMidTime = s.x1 - 0.5 * s.dx + 0.5 * myDuration;
  const t1 = ourMidTime - 0.5 * nFrames * timeStep + 0.5 * timeStep;
  return { nFrames, t1 };
}

/* Sound_resample (fon/Sound.cpp) with precision 50 */
function resample(s, samplingFrequency, precision) {
  const upfactor = samplingFrequency * s.dx;
  if (Math.abs(upfactor - 2.0) < 1e-6) throw new Error('Sound_upsample not implemented');
  if (Math.abs(upfactor - 1.0) < 1e-6) return { ...s, z: s.z.slice() };
  const numberOfSamples = iround((s.xmax - s.xmin) * samplingFrequency);
  let src = s;
  if (upfactor < 1.0) {
    const anti = 1000;
    const nfft = pow2up(s.nx + anti * 2);
    const re = new Float64Array(nfft), im = new Float64Array(nfft);
    for (let i = 1; i <= s.nx; i++) re[anti + i - 1] = s.z[i];
    fft(re, im, false);
    // Praat zeroes NR-layout entries data[i] for i >= cut, and data[2] (Nyquist).
    // NR layout: data[1]=DC, data[2]=Nyquist, data[2k+1]=Re(k), data[2k+2]=Im(k).
    const cut = ifloor(upfactor * nfft);
    for (let k = 1; k < nfft / 2; k++) {
      const zeroRe = 2 * k + 1 >= cut, zeroIm = 2 * k + 2 >= cut;
      if (zeroRe) { re[k] = 0; re[nfft - k] = 0; }
      if (zeroIm) { im[k] = 0; im[nfft - k] = 0; }
    }
    re[nfft / 2] = 0; im[nfft / 2] = 0;
    if (1 >= cut) { re[0] = 0; }
    fft(re, im, true);
    const z = new Float64Array(s.nx + 1);
    for (let i = 1; i <= s.nx; i++) z[i] = re[anti + i - 1] / nfft;
    src = { ...s, z };
  }
  const dxNew = 1 / samplingFrequency;
  const x1New = 0.5 * (s.xmin + s.xmax - (numberOfSamples - 1) / samplingFrequency);
  const z = new Float64Array(numberOfSamples + 1);
  for (let i = 1; i <= numberOfSamples; i++) {
    const x = x1New + (i - 1) * dxNew;
    const index = (x - src.x1) / src.dx + 1.0;
    z[i] = interpolateSinc(src.z, src.nx, index, precision);
  }
  return { z, nx: numberOfSamples, dx: dxNew, x1: x1New, xmin: s.xmin, xmax: s.xmax };
}

function preEmphasize(s, cutoff) {
  const f = Math.exp(-2 * PI * cutoff * s.dx);
  if (f !== 0) for (let i = s.nx; i >= 2; i--) s.z[i] -= f * s.z[i - 1];
}

/* ---------------- Sound_to_PowerCepstrogram (Praat 6.0.40 - 6.4.38, LPC/PowerCepstrogram.cpp) ---------------- */
function soundToPowerCepstrogram(me, pitchFloor, dt, maximumFrequency, preEmphasisFrequency) {
  const analysisWidth = 3.0 / pitchFloor;
  let windowDuration = 2.0 * analysisWidth; // Gaussian window
  if (windowDuration > me.dx * me.nx) windowDuration = me.dx * me.nx;
  const samplingFrequency = 2 * maximumFrequency;
  const sound = resample(me, samplingFrequency, 50);
  if (preEmphasisFrequency < 0.5 / sound.dx) preEmphasize(sound, preEmphasisFrequency);
  const { nFrames, t1 } = shortTermAnalysis(me, windowDuration, dt); // on the original sound
  const frameSize = cRound(windowDuration * samplingFrequency);     // Sound_createSimple
  // Sound_createGaussian
  const win = new Float64Array(frameSize + 1);
  const imid = 0.5 * (frameSize + 1), edge = Math.exp(-12.0);
  for (let i = 1; i <= frameSize; i++) win[i] = (Math.exp(-48.0 * (i - imid) * (i - imid) / (frameSize + 1) / (frameSize + 1)) - edge) / (1 - edge);
  let nfft = 2; while (nfft < frameSize) nfft *= 2;
  const nq = nfft / 2 + 1;
  const qmax = 0.5 * nfft / samplingFrequency, dq = qmax / (nq - 1);
  const z = new Array(nq + 1);
  for (let iq = 1; iq <= nq; iq++) z[iq] = new Float64Array(nFrames + 1);
  const frame = new Float64Array(frameSize + 1);
  const re = new Float64Array(nfft), im = new Float64Array(nfft);
  const sdx = sound.dx;            // Sound_to_Spectrum scaling
  const specDx = 1.0 / (sdx * nfft); // Spectrum dx, also Spectrum_to_Sound scaling
  for (let iframe = 1; iframe <= nFrames; iframe++) {
    const t = t1 + (iframe - 1) * dt;
    // Sound_into_Sound (sound, sframe, t - windowDuration / 2)
    const index = iround((t - windowDuration / 2 - sound.x1) / sound.dx + 1.0);
    let mean = 0;
    for (let i = 1; i <= frameSize; i++) { const j = index - 1 + i; frame[i] = (j < 1 || j > sound.nx) ? 0.0 : sound.z[j]; mean += frame[i]; }
    mean /= frameSize; // Vector_subtractMean
    re.fill(0); im.fill(0);
    for (let i = 1; i <= frameSize; i++) re[i - 1] = (frame[i] - mean) * win[i]; // Sounds_multiply
    fft(re, im, false); // Sound_to_Spectrum (fast)
    // Spectrum_to_PowerCepstrum: log power, imaginary part zero, back to time domain
    const L = new Float64Array(nq + 1);
    for (let k = 0; k < nq; k++) { const a = re[k] * sdx, b = (k === 0 || k === nfft / 2) ? 0 : im[k] * sdx; L[k + 1] = Math.log(a * a + b * b + 1e-300); }
    re.fill(0); im.fill(0);
    re[0] = L[1];
    for (let k = 1; k < nfft / 2; k++) { re[k] = L[k + 1]; re[nfft - k] = L[k + 1]; }
    re[nfft / 2] = L[nq];
    fft(re, im, true); // NUMrealft (-1): unnormalised inverse
    for (let i = 1; i <= nq; i++) { const v = re[i - 1] * specDx; z[i][iframe] = v * v; }
  }
  return { z, nx: nFrames, dx: dt, x1: t1, xmin: me.xmin, xmax: me.xmax, ny: nq, dy: dq, y1: 0, ymin: 0, ymax: qmax };
}
/* ---------------- Sampled_getMean with interpolation (fon/Sampled.cpp) ---------------- */
// value(i) returns sample i (1..nx) or NaN outside.
function sampledGetMeanInterpolated(nx, dx, x1, domMin, domMax, xmin, xmax, value) {
  if (xmin >= xmax) { xmin = domMin; xmax = domMax; }
  if (xmin === xmax) return NaN;
  if (xmin < domMin) xmin = domMin;
  if (xmax > domMax) xmax = domMax;
  if (xmax <= xmin) return NaN;
  const get = i => (i < 1 || i > nx) ? NaN : value(i);
  let sum = 0, range = 0;
  const iminR = 1.0 + Math.ceil((xmin - x1) / dx), imaxR = 1.0 + Math.floor((xmax - x1) / dx);
  const imin = iminR < 1 ? 1 : iminR, imax = imaxR > nx ? nx : imaxR;
  if (imin <= imax) {
    const leftEdge = x1 - 0.5 * dx, rightEdge = leftEdge + nx * dx;
    for (let i = imin; i <= imax; i++) { const v = value(i); if (!Number.isNaN(v)) { range += 1; sum += v; } }
    if (xmin > leftEdge) {
      let phase = (x1 + (imin - 1) * dx - xmin) / dx;
      const rightValue = get(imin), leftValue = get(imin - 1);
      if (!Number.isNaN(rightValue)) {
        range -= 0.5; sum -= 0.5 * rightValue;
        if (!Number.isNaN(leftValue)) { range += phase; sum += phase * (rightValue + 0.5 * phase * (leftValue - rightValue)); }
        else { if (phase > 0.5) phase = 0.5; range += phase; sum += phase * rightValue; }
      } else if (!Number.isNaN(leftValue) && phase > 0.5) { range += phase - 0.5; sum += (phase - 0.5) * leftValue; }
    }
    if (xmax < rightEdge) {
      let phase = (xmax - (x1 + (imax - 1) * dx)) / dx;
      const leftValue = get(imax), rightValue = get(imax + 1);
      if (!Number.isNaN(leftValue)) {
        range -= 0.5; sum -= 0.5 * leftValue;
        if (!Number.isNaN(rightValue)) { range += phase; sum += phase * (leftValue + 0.5 * phase * (rightValue - leftValue)); }
        else { if (phase > 0.5) phase = 0.5; range += phase; sum += phase * leftValue; }
      } else if (!Number.isNaN(rightValue) && phase > 0.5) { range += phase - 0.5; sum += (phase - 0.5) * rightValue; }
    }
  } else {
    const leftValue = get(imax), rightValue = get(imin);
    let phase1 = (xmin - (x1 + (imax - 1) * dx)) / dx, phase2 = (xmax - (x1 + (imax - 1) * dx)) / dx;
    if (imin === imax + 1) {
      if (!Number.isNaN(leftValue)) {
        if (!Number.isNaN(rightValue)) { range += phase2 - phase1; sum += (phase2 - phase1) * (leftValue + 0.5 * (phase1 + phase2) * (rightValue - leftValue)); }
        else if (phase1 < 0.5) { if (phase2 > 0.5) phase2 = 0.5; range += phase2 - phase1; sum += (phase2 - phase1) * leftValue; }
      } else if (!Number.isNaN(rightValue) && phase2 > 0.5) {
        if (phase1 < 0.5) phase1 = 0.5;
        range += phase2 - phase1; sum += (phase2 - phase1) * rightValue;
      }
    }
  }
  return range <= 0 ? NaN : sum / range;
}

/* ---------------- Line fits (dwsys/NUM2.cpp, melder/melder_sort.cpp) ---------------- */
function quantileSorted(a, n, factor) { // a 1-based, sorted
  if (n < 1) return 0.0;
  if (n === 1) return a[1];
  const place = factor * n + 0.5;
  let left = Math.floor(place);
  if (left < 1) left = 1;
  if (left >= n) left = n - 1;
  if (a[left + 1] === a[left]) return a[left];
  return a[left] + (place - left) * (a[left + 1] - a[left]);
}
function sort1(a, n) { const v = a.subarray(1, n + 1); v.sort(); }
// NUMlineFit_theil; complete = all pairs ("Robust slow"), else Theil's incomplete method ("Robust")
function lineFitTheil(x, y, n, complete, buf) {
  if (n === 1) return { m: 0.0, b: y[1] };
  if (n === 2) { const m = (y[2] - y[1]) / (x[2] - x[1]); return { m, b: y[1] - m * x[1] }; }
  let k;
  if (!complete) {
    k = Math.trunc(n / 2);
    const n2 = n % 2 === 1 ? k + 1 : k;
    for (let i = 1; i <= k; i++) buf[i] = (y[n2 + i] - y[i]) / (x[n2 + i] - x[i]);
  } else {
    k = 0;
    for (let i = 1; i < n; i++) for (let j = i + 1; j <= n; j++) buf[++k] = (y[j] - y[i]) / (x[j] - x[i]);
  }
  sort1(buf, k);
  const m = quantileSorted(buf, k, 0.5);
  for (let i = 1; i <= n; i++) buf[i] = y[i] - m * x[i];
  sort1(buf, n);
  return { m, b: quantileSorted(buf, n, 0.5) };
}
function lineFitLS(x, y, n) {
  let sx = 0; for (let i = 1; i <= n; i++) sx += x[i];
  const xmean = sx / n;
  let st2 = 0, m = 0;
  for (let i = 1; i <= n; i++) { const t = x[i] - xmean; st2 += t * t; m += t * y[i]; }
  m /= st2;
  let sy = 0; for (let i = 1; i <= n; i++) sy += y[i];
  return { m, b: (sy - sx * m) / n };
}

/* ---------------- PowerCepstrum (LPC/PowerCepstrum.cpp, 6.1.38) ---------------- */
const toDb = v => 10.0 * Math.log10(v + 1e-30);
// pc = {z (1-based), nx, dx, x1: 0, xmin: 0, xmax}
function fitTrendLine(pc, qmin, qmax, lineType, fitMethod, ws) {
  if (qmax <= qmin) { qmin = pc.xmin; qmax = pc.xmax; }
  let imin = 1 + Math.ceil((qmin - pc.x1) / pc.dx), imax = 1 + Math.floor((qmax - pc.x1) / pc.dx); // Matrix_getWindowSamplesX
  if (imin < 1) imin = 1;
  if (imax > pc.nx) imax = pc.nx;
  if (imin === 1 && lineType === 'exponential') imin = 2;
  const n = imax - imin + 1;
  for (let i = 1; i <= n; i++) {
    const isamp = imin + i - 1;
    let x = pc.x1 + (isamp - 1) * pc.dx;
    if (lineType === 'exponential') x = Math.log(x);
    ws.x[i] = x; ws.y[i] = toDb(pc.z[isamp]);
  }
  return fitMethod === 'leastSquares' ? lineFitLS(ws.x, ws.y, n)
    : lineFitTheil(ws.x, ws.y, n, fitMethod === 'robustSlow', ws.buf);
}
function subtractTrendLine(pc, m, b, lineType) {
  for (let j = 1; j <= pc.nx; j++) {
    let q = pc.x1 + (j - 1) * pc.dx;
    q = j === 1 ? 0.5 * pc.dx : q;
    const xq = lineType === 'exponential' ? Math.log(q) : q;
    let diff = toDb(pc.z[j]) - (m * xq + b);
    if (diff < 0) diff = 0;
    pc.z[j] = Math.exp(diff * Math.LN10 / 10.0) - 1e-30;
  }
}
// Vector_getMaximumAndX (fon/Vector.cpp, 6.1.38) on the dB values
function getMaximumAndX(y, nx, dx, x1, xmin, xmax, interpolationDepth) {
  let imin = Math.max(1, 1.0 + Math.ceil((xmin - x1) / dx)), imax = Math.min(nx, 1.0 + Math.floor((xmax - x1) / dx));
  if (imin > imax) throw new Error('No samples in peak search range.');
  let maximum = y[imin], x = imin;
  if (y[imax] > maximum) { maximum = y[imax]; x = imax; }
  if (imin === 1) imin++;
  if (imax === nx) imax--;
  for (let i = imin; i <= imax; i++) {
    if (y[i] > y[i - 1] && y[i] >= y[i + 1]) {
      const r = improveMaximum(y, nx, i, interpolationDepth);
      if (r.y > maximum) { maximum = r.y; x = r.x; }
    }
  }
  x = x1 + (x - 1) * dx;
  return { maximum, x: Math.min(Math.max(x, xmin), xmax) };
}

function movingAverage(xin, n, nwindow, xout) { // simple averaging, out of bound values are skipped
  for (let i = 1; i <= n; i++) {
    let jfrom = i - Math.trunc(nwindow / 2), jto = i + Math.trunc(nwindow / 2);
    if (nwindow % 2 === 0) jto--;
    if (jfrom < 1) jfrom = 1;
    if (jto > n) jto = n;
    let sum = 0;
    for (let j = jfrom; j <= jto; j++) sum += xin[j];
    xout[i] = sum / (jto - jfrom + 1);
  }
}

/* ---------------- PowerCepstrogram_getCPPS (6.0.40 / 6.1.38) ---------------- */
const CPPS_DEFAULTS = { // Murton, Hillman & Mehta 2020; Watts et al. 2017; Brockmann-Bauser et al. 2019
  subtractTrendBeforeSmoothing: false, timeAveragingWindow: 0.01, quefrencyAveragingWindow: 0.001,
  pitchFloor: 60, pitchCeiling: 330, interpolation: 'parabolic', qminFit: 0.001, qmaxFit: 0.0,
  lineType: 'straight', fitMethod: 'robust',
  smoothing: 'movingAverage', // 'movingAverage' = Praat 6.0.x (the version behind the published norms); 'interpolated' = Praat 6.1 - 6.4.38
};
function getCPPS(cg, opts) {
  const o = Object.assign({}, CPPS_DEFAULTS, opts || {});
  const nq = cg.ny, nt = cg.nx;
  const pcDx = cg.ymax / (nq - 1); // PowerCepstrum_create
  const pc = { z: new Float64Array(nq + 1), nx: nq, dx: pcDx, x1: 0, xmin: 0, xmax: cg.ymax };
  const maxPairs = o.fitMethod === 'robustSlow' ? nq * (nq - 1) / 2 : nq;
  const ws = { x: new Float64Array(nq + 1), y: new Float64Array(nq + 1), buf: new Float64Array(Math.max(maxPairs, nq) + 1) };
  // 1. optional trend subtraction
  let m = cg.z;
  if (o.subtractTrendBeforeSmoothing) {
    m = m.map(r => r ? r.slice() : r);
    for (let it = 1; it <= nt; it++) {
      for (let iq = 1; iq <= nq; iq++) pc.z[iq] = m[iq][it];
      const f = fitTrendLine(pc, o.qminFit, o.qmaxFit, o.lineType, o.fitMethod, ws);
      subtractTrendLine(pc, f.m, f.b, o.lineType);
      for (let iq = 1; iq <= nq; iq++) m[iq][it] = pc.z[iq];
    }
  }
  // 2. smoothing across time, then across quefrency
  const sm = m.map(r => r ? r.slice() : r);
  const nTime = ifloor(o.timeAveragingWindow / cg.dx), nQue = ifloor(o.quefrencyAveragingWindow / cg.dy);
  if (o.smoothing === 'movingAverage') {
    // Praat 6.0.x: NUMvector_smoothByMovingAverage (dwsys/NUM2.cpp)
    if (nTime > 1) for (let iq = 1; iq <= nq; iq++) movingAverage(m[iq], nt, nTime, sm[iq]);
    if (nQue > 1) {
      const qin = new Float64Array(nq + 1), qout = new Float64Array(nq + 1);
      for (let it = 1; it <= nt; it++) {
        for (let iq = 1; iq <= nq; iq++) qin[iq] = sm[iq][it];
        movingAverage(qin, nq, nQue, qout);
        for (let iq = 1; iq <= nq; iq++) sm[iq][it] = qout[iq];
      }
    }
  } else {
    // Praat 6.1 - 6.4.38: PowerCepstrogram_smoothRectangular (interpolating means)
    if (nTime > 1) {
      const half = 0.5 * o.timeAveragingWindow;
      for (let iq = 1; iq <= nq; iq++) {
        const row = m[iq], out = sm[iq];
        for (let it = 1; it <= nt; it++) {
          const xmid = cg.x1 + (it - 1) * cg.dx;
          out[it] = sampledGetMeanInterpolated(nt, cg.dx, cg.x1, cg.xmin, cg.xmax, xmid - half, xmid + half, i => row[i]);
        }
      }
    }
    if (nQue > 1 && o.quefrencyAveragingWindow / pcDx > 1.0) {
      const half = 0.5 * o.quefrencyAveragingWindow;
      const tmp = new Float64Array(nq + 1);
      for (let it = 1; it <= nt; it++) {
        for (let iq = 1; iq <= nq; iq++) tmp[iq] = sm[iq][it];
        for (let iq = 1; iq <= nq; iq++) {
          const xmid = (iq - 1) * pcDx;
          sm[iq][it] = sampledGetMeanInterpolated(nq, pcDx, 0, 0, cg.ymax, xmid - half, xmid + half, i => tmp[i]);
        }
      }
    }
  }
  // 3. PowerCepstrogram_to_Table_cpp -> mean of column "cpp"
  const depth = o.interpolation === 'none' ? 0 : o.interpolation === 'parabolic' ? 1 : o.interpolation === 'cubic' ? 2 : o.interpolation === 'sinc70' ? 3 : 4;
  const db = new Float64Array(nq + 1);
  const perFrame = new Float64Array(nt + 1), quefrency = new Float64Array(nt + 1);
  let sum = 0;
  for (let it = 1; it <= nt; it++) {
    for (let iq = 1; iq <= nq; iq++) pc.z[iq] = sm[iq][it];
    const f = fitTrendLine(pc, o.qminFit, o.qmaxFit, o.lineType, o.fitMethod, ws);
    for (let iq = 1; iq <= nq; iq++) db[iq] = toDb(pc.z[iq]);
    const pk = getMaximumAndX(db, nq, pcDx, 0, 1.0 / o.pitchCeiling, 1.0 / o.pitchFloor, depth);
    const xq = o.lineType === 'exponential' ? Math.log(pk.x) : pk.x;
    const cpp = pk.maximum - (f.m * xq + f.b);
    perFrame[it] = cpp; quefrency[it] = pk.x;
    sum += cpp;
  }
  return { cpps: sum / nt, perFrame, quefrency, times: Array.from({ length: nt }, (_, i) => cg.x1 + i * cg.dx) };
}

function cpps(sound, opts) {
  const cg = soundToPowerCepstrogram(sound, 60, 0.002, 5000, 50);
  return getCPPS(cg, opts).cpps;
}
/* ---------------- Sound_to_Pitch_any, cross-correlation (FCC_ACCURATE) ---------------- */
function soundToHarmonicityCC(me, dt, pitchFloor, silenceThreshold, periodsPerWindow) {
  const voicingThreshold = 0.0, octaveCost = 0.0;
  let pitchCeiling = 0.5 / me.dx;
  let maxnCandidates = 15;
  if (maxnCandidates < pitchCeiling / pitchFloor) maxnCandidates = ifloor(pitchCeiling / pitchFloor);
  const duration = me.dx * me.nx;
  if (pitchFloor < periodsPerWindow / duration) throw new Error('Sound too short for HNR.');
  const nsampPeriod = ifloor(1.0 / me.dx / pitchFloor);
  const halfnsampPeriod = Math.trunc(nsampPeriod / 2) + 1;
  pitchCeiling = Math.min(pitchCeiling, 0.5 / me.dx);
  const dtWindow = periodsPerWindow / pitchFloor;
  let nsampWindow = ifloor(dtWindow / me.dx);
  const halfnsampWindow = Math.trunc(nsampWindow / 2) - 1;
  if (halfnsampWindow < 2) throw new Error('Analysis window too short.');
  nsampWindow = halfnsampWindow * 2;
  const maximumLag = Math.min(ifloor(nsampWindow / periodsPerWindow) + 2, nsampWindow);
  const { nFrames, t1 } = shortTermAnalysis(me, 1.0 / pitchFloor + dtWindow, dt);
  const z = me.z, nx = me.nx;
  let mean = 0; for (let i = 1; i <= nx; i++) mean += z[i]; mean /= nx;
  let globalPeak = 0; for (let i = 1; i <= nx; i++) { const v = Math.abs(z[i] - mean); if (v > globalPeak) globalPeak = v; }
  const hnr = new Float64Array(nFrames + 1).fill(-200);
  const f0 = new Float64Array(nFrames + 1);
  if (globalPeak === 0) return { values: hnr, f0, nFrames, t1, dt };
  const brentIxmax = ifloor(nsampWindow * 1.0);
  const rsize = 2 * nsampWindow + 1;
  const rbuf = new Float64Array(rsize + 1); // reused across frames, as in Praat (one thread)
  const R = k => rbuf[1 + nsampWindow + k];
  const frame = new Float64Array(nsampWindow + 1);
  for (let iframe = 1; iframe <= nFrames; iframe++) {
    const t = t1 + (iframe - 1) * dt;
    const leftSample = ifloor((t - me.x1) / me.dx + 1.0), rightSample = leftSample + 1;
    let startSample = rightSample - nsampPeriod, endSample = leftSample + nsampPeriod;
    let localMean = 0;
    for (let i = startSample; i <= endSample; i++) localMean += z[i];
    localMean /= 2 * nsampPeriod;
    startSample = rightSample - halfnsampWindow;
    for (let j = 1, i = startSample; j <= nsampWindow; j++) frame[j] = z[i++] - localMean;
    let localPeak = 0;
    let s0 = halfnsampWindow + 1 - halfnsampPeriod; if (s0 < 1) s0 = 1;
    let e0 = halfnsampWindow + halfnsampPeriod; if (e0 > nsampWindow) e0 = nsampWindow;
    for (let j = s0; j <= e0; j++) { const v = Math.abs(frame[j]); if (v > localPeak) localPeak = v; }
    const intensity = localPeak > globalPeak ? 1.0 : localPeak / globalPeak;
    // forward cross-correlation
    const startTime = t - 0.5 * (1.0 / pitchFloor + dtWindow);
    let localSpan = maximumLag + nsampWindow;
    let ss = ifloor((startTime - me.x1) / me.dx + 1.0); if (ss < 1) ss = 1;
    if (localSpan > nx + 1 - ss) localSpan = nx + 1 - ss;
    const localMaximumLag = localSpan - nsampWindow;
    const offset = ss - 1;
    let sumx2 = 0;
    for (let i = 1; i <= nsampWindow; i++) { const x = z[offset + i] - localMean; sumx2 += x * x; }
    let sumy2 = sumx2;
    rbuf[1 + nsampWindow] = 1.0;
    for (let i = 1; i <= localMaximumLag; i++) {
      const y0 = z[offset + i] - localMean, yZ = z[offset + i + nsampWindow] - localMean;
      sumy2 += yZ * yZ - y0 * y0;
      let product = 0;
      for (let j = 1; j <= nsampWindow; j++) product += (z[offset + j] - localMean) * (z[offset + i + j] - localMean);
      const x2y2 = sumx2 * sumy2;
      const v = x2y2 <= 0 ? 0 : product / Math.sqrt(x2y2);
      rbuf[1 + nsampWindow + i] = v; rbuf[1 + nsampWindow - i] = v;
    }
    // candidates
    const unvoicedStrength = voicingThreshold + Math.max(0.0, silenceThreshold <= 0 ? 0.0 : 2.0 - intensity / (silenceThreshold / (1.0 + voicingThreshold)));
    if (localPeak === 0) continue; // only the voiceless candidate
    const cands = []; // {freq, strength, imax}
    for (let i = 2; i < maximumLag && i < brentIxmax; i++) {
      const ri = R(i), rm = R(i - 1), rp = R(i + 1);
      if (ri > 0.5 * voicingThreshold && ri > rm && ri >= rp) {
        const dr = 0.5 * (rp - rm);
        const d2r = (ri - rm) + (ri - rp);
        const freq = 1.0 / me.dx / (i + dr / d2r);
        const off = -brentIxmax - 1;
        let strength = interpolateSinc(rbuf, rsize, 1.0 / me.dx / freq - off, 30);
        if (strength > 1.0) strength = 1.0 / strength;
        if (cands.length + 1 < maxnCandidates) cands.push({ freq, strength, imax: i });
        else {
          let weakest = 2.0, place = -1;
          for (let k = 0; k < cands.length; k++) {
            const ls = cands[k].strength - octaveCost * Math.log2(pitchFloor / cands[k].freq);
            if (ls < weakest) { weakest = ls; place = k; }
          }
          if (strength - octaveCost * Math.log2(pitchFloor / freq) <= weakest) place = -1;
          if (place >= 0) cands[place] = { freq, strength, imax: i };
        }
      }
    }
    // second pass: sinc700 refinement (only candidates that can still win; refinement moves strength by far less than 0.05)
    let best = -Infinity;
    for (const c of cands) if (c.strength > best) best = c.strength;
    let winner = null, winStrength = unvoicedStrength; // candidate 1 (voiceless) wins ties
    for (const c of cands) {
      if (c.strength < best - 0.05 && c.strength < unvoicedStrength - 0.05) continue;
      if (c.strength < best - 0.05) continue;
      const off = -brentIxmax - 1;
      const r = improveMaximum(rbuf, rsize, c.imax - off, 4);
      let xmid = r.x + off, ymid = r.y;
      const f = 1.0 / me.dx / xmid;
      if (ymid > 1.0) ymid = 1.0 / ymid;
      const voiced = f > 0.0 && f < pitchCeiling;
      const delta = voiced ? ymid : unvoicedStrength;
      if (delta > winStrength) { winStrength = delta; winner = voiced ? { f, s: ymid } : null; }
    }
    if (winner) {
      const r = winner.s;
      hnr[iframe] = r <= 1e-15 ? -150.0 : r > 1.0 - 1e-15 ? 150.0 : 10.0 * Math.log10(r / (1.0 - r));
      f0[iframe] = winner.f;
    }
  }
  return { values: hnr, f0, nFrames, t1, dt };
}

function hnr(sound) {
  const h = soundToHarmonicityCC(sound, 0.01, 75, 0.1, 1.0);
  let sum = 0, n = 0;
  for (let i = 1; i <= h.nFrames; i++) if (h.values[i] !== -200) { sum += h.values[i]; n++; }
  return n ? sum / n : NaN;
}

/* ---------------- App helper: find the sustained vowel and measure it ---------------- */
// Not part of Praat. Finds the longest stretch of steady phonation (10 ms frames within 25 dB of the
// loudest frame), drops onset and offset (0.3 s each) and keeps at most the middle 3 s, as clinical
// protocols do for sustained /a/. Then runs the Praat measures on that excerpt.
function selectVowel(x, sr) {
  const hop = Math.round(0.01 * sr), n = Math.floor(x.length / hop);
  const db = new Float64Array(n);
  let mx = -Infinity;
  for (let f = 0; f < n; f++) {
    let e = 0; for (let i = f * hop; i < (f + 1) * hop; i++) e += x[i] * x[i];
    db[f] = 10 * Math.log10(e / hop + 1e-20); if (db[f] > mx) mx = db[f];
  }
  if (mx < -60) throw new Error('quiet');
  const on = f => db[f] > mx - 25;
  let best = [0, -1], start = -1, gap = 0;
  for (let f = 0; f <= n; f++) {
    if (f < n && on(f)) { if (start < 0) start = f; gap = 0; }
    else if (start >= 0) {
      gap++;
      if (gap > 5 || f === n) { const end = f - gap; if (end - start > best[1] - best[0]) best = [start, end]; start = -1; gap = 0; }
    }
  }
  let a = (best[0] + 30) * hop, b = (best[1] + 1 - 30) * hop;
  const maxLen = 3 * sr;
  if (b - a > maxLen) { const mid = (a + b) / 2; a = Math.round(mid - maxLen / 2); b = a + maxLen; }
  if (b - a < 1.0 * sr) throw new Error('short');
  return { start: a, end: b };
}
function analyzeVowel(samples, sr) {
  let peak = 0, clipped = 0;
  for (let i = 0; i < samples.length; i++) { const v = Math.abs(samples[i]); if (v > peak) peak = v; if (v >= 0.99) clipped++; }
  const seg = selectVowel(samples, sr);
  const sound = makeSound(samples.subarray(seg.start, seg.end), sr);
  const c = cpps(sound);
  const h = soundToHarmonicityCC(sound, 0.01, 75, 0.1, 1.0);
  let sum = 0, nv = 0; const fs = [];
  for (let i = 1; i <= h.nFrames; i++) if (h.values[i] !== -200) { sum += h.values[i]; nv++; fs.push(h.f0[i]); }
  fs.sort((p, q) => p - q);
  return { cpps: c, hnr: nv ? sum / nv : NaN, f0: fs.length ? fs[fs.length >> 1] : NaN,
    duration: (seg.end - seg.start) / sr, peak, clipped: clipped > 10 };
}

const cRound = x => (x < 0 ? -Math.round(-x) : Math.round(x)); // C round(): halves away from zero
const api = { analyzeVowel, selectVowel, makeSound, cpps, hnr, soundToPowerCepstrogram, getCPPS, soundToHarmonicityCC, resample, interpolateSinc, improveMaximum, CPPS_DEFAULTS };
if (typeof module !== 'undefined' && module.exports) module.exports = api;
else root.PraatVoice = api;
})(typeof self !== 'undefined' ? self : this);
