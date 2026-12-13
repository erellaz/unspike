// ----------------------------------------------------------------------------
// Unspike.js  -  PixInsight PJSR Script
// Removes the diffraction spikes of stars from calibrated sub-exposures, before registration.
//
// No optics and no inversion.  In each frame the spikes are found as straight lines through the stars at the
// spider's angles (4 arms at 90 deg or 6 at 60 deg, measured in the frame), measured against their flanks at the
// same distance from the star, pooled over all the stars of the frame into one radial template per arm (the template
// keeps the gaps of narrowband spikes), scaled to each star, corrected for the star's own departure from it (a level
// per arm and a radial tilt, where its spikes are bright enough to tell) and subtracted with the spikes' broad
// wings, through a matching kernel per star, arm and radius (adaptive subtraction, on by default).  The faint
// unsaturated stars take their amplitude from their flux.
//
// PROTOTYPE: the processing core is tested in Node on real frames and masters (tests/).  0.4 has run inside PixInsight;
// 0.5 has not yet.
//
// Version 0.5 (prototype)
// 0.5: option "Work harder on the brightest stars": an extra pass on what is left along their arms; no more small marks
//      on the brightest star's arms where a field star hides them; works on deep, crowded masters.
// 0.4: saturated stars found by the shape of their plateau (the biggest star could be missed, or one star counted and
//      subtracted several times); field stars lying on a spike no longer taken for the spike; stars beside a brighter
//      one's spike measured again after its subtraction.
// Author: Erellaz
// License: MIT (see the LICENSE file next to this script)
//
// Script > BlackRig > Unspike
// ----------------------------------------------------------------------------

#feature-id    Unspike : BlackRig > Unspike
#feature-info  Removes the diffraction spikes of stars from calibrated sub-exposures \
   before registration, with one radial template per spike arm measured in each frame.

#include <pjsr/Sizer.jsh>
#include <pjsr/FrameStyle.jsh>
#include <pjsr/TextAlign.jsh>
#include <pjsr/UndoFlag.jsh>
#include <pjsr/NumericControl.jsh>
#include <pjsr/DataType.jsh>

#define US_VERSION   "0.5"

// ============================================================================
// ==== CORE BEGIN
// Pure ECMAScript 5: no PixInsight object below this line (the tests run it in Node).
// Coordinates: pixel (x, y) has its centre at (x, y); angles in radians from +x towards +y (down the rows).
// ============================================================================

var US_MIN_PIX = 1e-6;          // at or below: no data (registration border)

function US_num(v, d) { return (typeof v === "number" && v === v) ? v : d; }
function US_clip(v, lo, hi) { return v < lo ? lo : (v > hi ? hi : v); }

// k-th smallest (0-based) of a[0 .. n), a partially reordered (Hoare quickselect).
function US_select(a, n, k) {
   var lo = 0, hi = n - 1;
   while (hi > lo) {
      var pivot = a[(lo + hi) >> 1], i = lo, j = hi;
      while (i <= j) {
         while (a[i] < pivot) i++;
         while (a[j] > pivot) j--;
         if (i <= j) { var t = a[i]; a[i] = a[j]; a[j] = t; i++; j--; }
      }
      if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k];
   }
   return a[k];
}
// Median of a[0 .. n) (mean of the two middle values for even n); a is reordered.
function US_median(a, n) {
   if (n <= 0) return NaN;
   var m = n >> 1, hi = US_select(a, n, m), lo = -Infinity, i;
   if (n & 1) return hi;
   for (i = 0; i < m; i++) if (a[i] > lo) lo = a[i];
   return 0.5 * (lo + hi);
}
function US_medianCopy(a, n) {
   var b = new Float64Array(n), i;
   for (i = 0; i < n; i++) b[i] = a[i];
   return US_median(b, n);
}
// 1.4826 x median absolute deviation from med.
function US_madSigma(a, n, med) {
   var b = new Float64Array(n), i;
   for (i = 0; i < n; i++) b[i] = Math.abs(a[i] - med);
   return 1.4826 * US_median(b, n);
}
// Weighted median of v[0 .. n) with weights w (> 0).
function US_wmedian(v, w, n) {
   var ord = [], i, tot = 0;
   for (i = 0; i < n; i++) if (w[i] > 0 && v[i] === v[i]) { ord.push(i); tot += w[i]; }
   if (!ord.length) return NaN;
   ord.sort(function (a, b) { return v[a] - v[b]; });
   var c = 0;
   for (i = 0; i < ord.length; i++) { c += w[ord[i]]; if (c >= 0.5 * tot) return v[ord[i]]; }
   return v[ord[ord.length - 1]];
}

// Cholesky factor (lower, row-major) of a symmetric positive-definite n x n matrix, or null.
function US_cholesky(A, n) {
   var L = new Float64Array(n * n), i, j, k, s;
   for (j = 0; j < n; j++) {
      s = A[j * n + j];
      for (k = 0; k < j; k++) s -= L[j * n + k] * L[j * n + k];
      if (!(s > 0)) return null;
      var d = Math.sqrt(s);
      L[j * n + j] = d;
      for (i = j + 1; i < n; i++) {
         s = A[i * n + j];
         for (k = 0; k < j; k++) s -= L[i * n + k] * L[j * n + k];
         L[i * n + j] = s / d;
      }
   }
   return L;
}
function US_cholSolve(L, n, b) {
   var x = new Float64Array(n), i, k, s;
   for (i = 0; i < n; i++) { s = b[i]; for (k = 0; k < i; k++) s -= L[i * n + k] * x[k]; x[i] = s / L[i * n + i]; }
   for (i = n - 1; i >= 0; i--) { s = x[i]; for (k = i + 1; k < n; k++) s -= L[k * n + i] * x[k]; x[i] = s / L[i * n + i]; }
   return x;
}
function US_solveSPD(A, n, b) { var L = US_cholesky(A, n); return L ? US_cholSolve(L, n, b) : null; }
// Diagonal of the inverse from the Cholesky factor.
function US_invDiag(L, n) {
   var d = new Float64Array(n), e = new Float64Array(n), i, j;
   for (i = 0; i < n; i++) {
      for (j = 0; j < n; j++) e[j] = i === j ? 1 : 0;
      d[i] = US_cholSolve(L, n, e)[i];
   }
   return d;
}

// ---------------------------------------------------------------------------
// Frame statistics
// ---------------------------------------------------------------------------

// Sky = median of a grid of pixels (every 8th of every 8th row); noise = 1.4826 MAD of (pixel - mean of its 4
// neighbours) / sqrt(1.25) on the same grid (the white noise per pixel, blind to the gradients of nebulae and
// halos); maximum over all pixels.
function US_frameStats(A, W, H) {
   var v = [], h = [], x, y, i, mx = -Infinity, N = W * H;
   for (y = 4; y < H - 1; y += 8) for (x = 4; x < W - 1; x += 8) {
      i = y * W + x;
      if (!(A[i] > US_MIN_PIX)) continue;
      v.push(A[i]);
      h.push(A[i] - 0.25 * (A[i - 1] + A[i + 1] + A[i - W] + A[i + W]));
   }
   for (i = 0; i < N; i++) if (A[i] > mx) mx = A[i];
   var va = new Float64Array(v), ha = new Float64Array(h);
   var sky = US_median(va, va.length), hm = US_medianCopy(ha, ha.length);
   var sig = US_madSigma(ha, ha.length, hm) / Math.sqrt(1.25), nTop = 0;
   for (i = 0; i < N; i++) if (A[i] >= 0.999 * mx) nTop++;
   return { sky: sky, sig: sig, max: mx, nTop: nTop };
}

// Bilinear sample of A at (x, y); NaN outside the image or next to a pixel without data.
function US_bil(A, W, H, x, y) {
   if (!(x >= 0 && y >= 0 && x <= W - 1 && y <= H - 1)) return NaN;
   var x0 = Math.floor(x), y0 = Math.floor(y), fx = x - x0, fy = y - y0;
   if (x0 >= W - 1) { x0 = W - 2; fx = 1; }
   if (y0 >= H - 1) { y0 = H - 2; fy = 1; }
   var i = y0 * W + x0, a = A[i], b = A[i + 1], c = A[i + W], d = A[i + W + 1];
   if (!(a > US_MIN_PIX && b > US_MIN_PIX && c > US_MIN_PIX && d > US_MIN_PIX)) return NaN;
   return (a + fx * (b - a)) * (1 - fy) + (c + fx * (d - c)) * fy;
}

// ---------------------------------------------------------------------------
// Stars
// ---------------------------------------------------------------------------

// Local maxima of the 3x3 mean M above thr: M(x, y) >= every M of its (2h + 1)^2 window, and > those before it in
// raster order (a flat top gives one maximum per window).  Streams the image with a ring of 2h + 1 rows of M.
// Returns [{x, y, m}].
function US_localMaxima(A, W, H, thr, h) {
   var R = 2 * h + 1, M = new Float32Array(R * W), col = new Float64Array(W), out = [], x, y, yy, xx;
   for (y = 0; y < H + h; y++) {
      if (y < H) {
         var o = (y % R) * W;
         if (y < 1 || y >= H - 1) { for (x = 0; x < W; x++) M[o + x] = -Infinity; }
         else {
            var a = (y - 1) * W, b = y * W, c = (y + 1) * W;
            for (x = 0; x < W; x++) col[x] = A[a + x] + A[b + x] + A[c + x];
            M[o] = -Infinity; M[o + W - 1] = -Infinity;
            for (x = 1; x < W - 1; x++) M[o + x] = (col[x - 1] + col[x] + col[x + 1]) / 9;
         }
      }
      var yc = y - h;
      if (yc < 1 || yc >= H - 1) continue;
      var oc = (yc % R) * W, y0 = Math.max(0, yc - h), y1 = Math.min(H - 1, yc + h);
      for (x = 1; x < W - 1; x++) {
         var v = M[oc + x];
         if (!(v > thr)) continue;
         var ok = true, x0 = Math.max(0, x - h), x1 = Math.min(W - 1, x + h);
         for (yy = y0; yy <= y1 && ok; yy++) {
            var oy = (yy % R) * W;
            for (xx = x0; xx <= x1; xx++) {
               var u = M[oy + xx];
               if (u > v || (u === v && (yy < yc || (yy === yc && xx < x)))) { ok = false; break; }
            }
         }
         if (ok) out.push({ x: x, y: yc, m: v });
      }
   }
   return out;
}

// Median of the pixels with data in the annulus r0 <= r <= r1 around (cx, cy) (subsampled to about maxN pixels).
function US_annulusMedian(A, W, H, cx, cy, r0, r1, maxN) {
   var vals = [], x, y, a0 = r0 * r0, a1 = r1 * r1, step = 1, area = Math.PI * (a1 - a0);
   if (maxN && area > maxN) step = Math.ceil(Math.sqrt(area / maxN));
   for (y = Math.max(0, Math.floor(cy - r1)); y <= Math.min(H - 1, Math.ceil(cy + r1)); y += step)
      for (x = Math.max(0, Math.floor(cx - r1)); x <= Math.min(W - 1, Math.ceil(cx + r1)); x += step) {
         var r2 = (x - cx) * (x - cx) + (y - cy) * (y - cy);
         if (r2 < a0 || r2 > a1) continue;
         var v = A[y * W + x];
         if (v > US_MIN_PIX) vals.push(v);
      }
   if (!vals.length) return NaN;
   var f = new Float64Array(vals);
   return US_median(f, f.length);
}

// Saturated plateau of the star peaking near (x, y): the 4-connected pixels at or above frac x the brightest pixel
// within 2 px, searched within R px.  Returns {n, cx, cy, top, rmax}.
function US_plateau(A, W, H, x, y, frac, R) {
   var px = x, py = y, top = A[y * W + x], i, j;
   for (j = -2; j <= 2; j++) for (i = -2; i <= 2; i++) {
      var xx = x + i, yy = y + j;
      if (xx >= 0 && yy >= 0 && xx < W && yy < H && A[yy * W + xx] > top) { top = A[yy * W + xx]; px = xx; py = yy; }
   }
   var x0 = Math.max(0, px - R), y0 = Math.max(0, py - R), x1 = Math.min(W - 1, px + R), y1 = Math.min(H - 1, py + R);
   var w = x1 - x0 + 1, seen = new Uint8Array(w * (y1 - y0 + 1)), st = [px, py], lim = frac * top, n = 0, sx = 0, sy = 0;
   seen[(py - y0) * w + px - x0] = 1;
   while (st.length) {
      var cy = st.pop(), cx = st.pop();
      n++; sx += cx; sy += cy;
      var nb = [cx - 1, cy, cx + 1, cy, cx, cy - 1, cx, cy + 1];
      for (i = 0; i < 8; i += 2) {
         var ax = nb[i], ay = nb[i + 1];
         if (ax < x0 || ax > x1 || ay < y0 || ay > y1) continue;
         var k = (ay - y0) * w + ax - x0;
         if (seen[k] || A[ay * W + ax] < lim) continue;
         seen[k] = 1; st.push(ax, ay);
      }
   }
   sx /= n; sy /= n;
   // farthest patch pixel from the centroid, over the box searched
   var rm = 0;
   for (j = y0; j <= y1; j++) for (i = x0; i <= x1; i++)
      if (seen[(j - y0) * w + i - x0]) rm = Math.max(rm, (i - sx) * (i - sx) + (j - sy) * (j - sy));
   return { n: n, cx: sx, cy: sy, top: top, rmax: Math.sqrt(rm) };
}

// Flat top of the star peaking near (x, y): its patch at or above 0.9 of its top when the patch's radius exceeds both
// 1.8 x that of a Moffat star of the seeing (al, be) and 1.4 px, its extent stays within 3 radii (not a trail or a
// row of hot pixels) and the median of the ring 1.5 fwhm outside is below half the top.  Returns the plateau
// {n, cx, cy, top, rs} or null.
function US_flatTop(A, W, H, x, y, fw, al, be) {
   var pl = US_plateau(A, W, H, x, y, 0.9, 300);
   pl.rs = Math.sqrt(pl.n / Math.PI);
   if (pl.rs < Math.max(1.4, 1.8 * al * Math.sqrt(Math.pow(0.9, -1 / be) - 1))) return null;
   if (pl.rmax > 3 * pl.rs + 1) return null;
   var ring = US_annulusMedian(A, W, H, pl.cx, pl.cy, pl.rs + 1.5 * fw - 1, pl.rs + 1.5 * fw + 1, 0);
   return ring < 0.5 * pl.top ? pl : null;
}

// Sum of (A - bg) over the pixels with data within r of (cx, cy).
function US_aperture(A, W, H, cx, cy, r, bg) {
   var s = 0, x, y, r2 = r * r;
   for (y = Math.max(0, Math.floor(cy - r)); y <= Math.min(H - 1, Math.ceil(cy + r)); y++)
      for (x = Math.max(0, Math.floor(cx - r)); x <= Math.min(W - 1, Math.ceil(cx + r)); x++) {
         if ((x - cx) * (x - cx) + (y - cy) * (y - cy) > r2) continue;
         var v = A[y * W + x];
         if (v > US_MIN_PIX) s += v - bg;
      }
   return s;
}

// Robust Moffat fit (soft-L1 loss of scale fs) on the (2 half + 1)^2 box at integer (x, y):
//   A (1 + ((X - x0)^2 + (Y - y0)^2) / al^2)^-be + b, by Levenberg-Marquardt on the reweighted problem.
// Returns {p: [A, x0, y0, al, be, b], fwhm, beta, rms (relative to A)} or null.
function US_moffatFit(A, W, H, x, y, half, bg, fs) {
   var n = 2 * half + 1, N = n * n, c = new Float64Array(N), X = new Float64Array(N), Y = new Float64Array(N), i, j, k = 0, mx = -Infinity;
   for (j = -half; j <= half; j++) for (i = -half; i <= half; i++) { c[k] = A[(y + j) * W + x + i]; X[k] = i; Y[k] = j; if (c[k] > mx) mx = c[k]; k++; }
   var lb = [0, -3, -3, 0.5, 1.2, -1], ub = [10, 3, 3, 30, 12, 1], p = [mx - bg, 0, 0, 3, 3, bg];
   for (i = 0; i < 6; i++) p[i] = US_clip(p[i], lb[i], ub[i]);
   var r = new Float64Array(N), J = new Float64Array(N * 6), m;
   function resid(q, wantJ) {
      var cost = 0;
      for (var mm = 0; mm < N; mm++) {
         var dx = X[mm] - q[1], dy = Y[mm] - q[2], al2 = q[3] * q[3], u = 1 + (dx * dx + dy * dy) / al2, lu = Math.log(u), f = Math.exp(-q[4] * lu);
         r[mm] = q[0] * f + q[5] - c[mm];
         var z = r[mm] * r[mm] / (fs * fs);
         cost += 2 * (Math.sqrt(1 + z) - 1);
         if (wantJ) {
            var g = -q[0] * q[4] * f / u;
            J[mm * 6] = f; J[mm * 6 + 1] = g * (-2 * dx / al2); J[mm * 6 + 2] = g * (-2 * dy / al2);
            J[mm * 6 + 3] = g * (-2 * (dx * dx + dy * dy) / (al2 * q[3])); J[mm * 6 + 4] = -q[0] * f * lu; J[mm * 6 + 5] = 1;
         }
      }
      return cost;
   }
   var cost = resid(p, true), lam = 1e-3, it;
   for (it = 0; it < 100; it++) {
      var Nm = new Float64Array(36), g6 = new Float64Array(6), a, b;
      for (m = 0; m < N; m++) {
         var w = 1 / Math.sqrt(1 + r[m] * r[m] / (fs * fs));
         for (a = 0; a < 6; a++) { var wa = w * J[m * 6 + a]; g6[a] -= wa * r[m]; for (b = 0; b <= a; b++) Nm[a * 6 + b] += wa * J[m * 6 + b]; }
      }
      for (a = 0; a < 6; a++) for (b = 0; b < a; b++) Nm[b * 6 + a] = Nm[a * 6 + b];
      var improved = false;
      for (var tr = 0; tr < 12; tr++) {
         var M2 = new Float64Array(Nm);
         for (a = 0; a < 6; a++) M2[a * 6 + a] = Nm[a * 6 + a] * (1 + lam) + 1e-30;
         var st = US_solveSPD(M2, 6, g6);
         if (!st) { lam *= 10; continue; }
         var q = [];
         for (a = 0; a < 6; a++) q.push(US_clip(p[a] + st[a], lb[a], ub[a]));
         var cq = resid(q, false);
         if (cq < cost) {
            var dc = cost - cq;
            p = q; cost = resid(p, true); lam = Math.max(lam / 3, 1e-9); improved = true;
            if (dc < 1e-10 * cost) it = 1000;
            break;
         }
         lam *= 10;
      }
      if (!improved) break;
   }
   resid(p, false);
   var ss = 0;
   for (m = 0; m < N; m++) ss += r[m] * r[m];
   if (!(p[0] > 0)) return null;
   return { p: p, fwhm: 2 * p[3] * Math.sqrt(Math.pow(2, 1 / p[4]) - 1), beta: p[4], rms: Math.sqrt(ss / N) / p[0] };
}

// Stars of the frame.  Local maxima of the 3x3 mean at least 5 noise sd above the sky, kept when they stand 5 sd
// above their own surroundings (the median of the annulus 6 to 10 px).  Seeing: Moffat fits on up to 30 isolated
// unsaturated stars (excess 40 to 500 sd, below half the saturation level, no other maximum within 15 px); median
// FWHM and beta.  Saturated stars are found by their shape, not by the frame's maximum: after calibration, registration
// or integration the plateaus lie below it (0.94 of it in frames where a few odd pixels reach 1) and differ from star to
// star.  Every maximum brighter than 0.3 x the frame's maximum, from the brightest down, is flooded at 0.9 of its top; it
// is a flat top when that patch is clearly wider than an unsaturated star's (see US_flatTop) and falls steeply around it
// (a galaxy core does not).  This starts from all the maxima, before the excess test: inside a plateau wider than the
// 6 - 10 px annulus the excess is about zero, and what stands out of a giant star is only the ripple of its plateau's
// rim.  One star per plateau: centre = its centroid, radius rs = sqrt(n / pi); the other maxima within rs + fwhm of it
// are the same star.  satLevel: the 20 % quantile of the flat tops.
// Brightness: aperture flux within max(3 fwhm, rs + 2 fwhm) above the annulus median; for saturated stars at least
// the flux of a Moffat star of the seeing whose top is cut at the plateau radius (a lower bound either way, used only
// to rank the stars).  Returns {all: [maxima {x, y, m, bg, e}], bright: [stars by decreasing brightness], fw, be,
// satLevel, satCut, nSee, nFlat}.
function US_findStars(F, P) {
   var A = F.A, W = F.W, H = F.H, i, j, k;
   var raw = US_localMaxima(A, W, H, F.sky + 5 * F.sig, 4), all = [];
   for (i = 0; i < raw.length; i++) {
      var q = raw[i], bg = US_annulusMedian(A, W, H, q.x, q.y, 6, 10, 0);
      if (!(bg === bg)) continue;
      var e = q.m - bg;
      if (e < 5 * F.sig) continue;
      all.push({ x: q.x, y: q.y, m: q.m, bg: bg, e: e });
   }
   // seeing
   var grid = {}, cs = 16;
   for (i = 0; i < all.length; i++) {
      var key = Math.floor(all[i].x / cs) + "," + Math.floor(all[i].y / cs);
      (grid[key] || (grid[key] = [])).push(i);
   }
   function crowded(i) {
      var s = all[i], gx = Math.floor(s.x / cs), gy = Math.floor(s.y / cs), a, b, t;
      for (b = gy - 1; b <= gy + 1; b++) for (a = gx - 1; a <= gx + 1; a++) {
         var L = grid[a + "," + b];
         if (!L) continue;
         for (t = 0; t < L.length; t++) {
            var o = all[L[t]];
            if (L[t] !== i && Math.abs(o.x - s.x) <= 15 && Math.abs(o.y - s.y) <= 15) return true;
         }
      }
      return false;
   }
   var cand = [];
   for (i = 0; i < all.length; i++) {
      var s0 = all[i];
      if (s0.e >= 40 * F.sig && s0.e <= 500 * F.sig && s0.m < 0.5 * F.max && s0.x >= 16 && s0.y >= 16 && s0.x < W - 16 && s0.y < H - 16) cand.push(i);
   }
   // spread the fits over the brightness range: every k-th candidate by excess
   cand.sort(function (a, b) { return all[b].e - all[a].e; });
   var fw = [], be = [], step = Math.max(1, Math.floor(cand.length / 60));
   for (k = 0; k < cand.length && fw.length < 30; k += step) {
      if (crowded(cand[k])) continue;
      var c0 = all[cand[k]], fit = US_moffatFit(A, W, H, c0.x, c0.y, 12, c0.bg, 5 * F.sig);
      if (fit && fit.rms < 0.05 && fit.fwhm > 1 && fit.fwhm < 30) { fw.push(fit.fwhm); be.push(fit.beta); }
   }
   var FW = fw.length ? US_medianCopy(fw, fw.length) : 3, BE = be.length ? US_medianCopy(be, be.length) : 3;
   if (P.fwhm > 0) FW = P.fwhm;
   var al = FW / (2 * Math.sqrt(Math.pow(2, 1 / BE) - 1));
   // flat tops, from the brightest maximum down
   var flat = [], tops = [], hi = [];
   for (i = 0; i < raw.length; i++) if (raw[i].m >= 0.3 * F.max) hi.push(raw[i]);
   hi.sort(function (a, b) { return b.m - a.m; });
   function within(list, x, y) {
      for (var t = 0; t < list.length; t++) {
         var o = list[t], lim = o.rs + Math.max(FW, 2);
         if ((o.cx - x) * (o.cx - x) + (o.cy - y) * (o.cy - y) < lim * lim) return true;
      }
      return false;
   }
   for (i = 0; i < hi.length; i++) {
      if (within(flat, hi[i].x, hi[i].y)) continue;
      var ft = US_flatTop(A, W, H, hi[i].x, hi[i].y, FW, al, BE);
      if (!ft || within(flat, ft.cx, ft.cy)) continue;
      flat.push(ft); tops.push(ft.top);
   }
   tops.sort(function (a, b) { return a - b; });
   var satLevel = tops.length ? tops[Math.floor(0.2 * tops.length)] : (F.nTop >= 5 ? F.max : Infinity);
   var satCut = P.satFrac * satLevel;
   // bright stars: the flat tops, then the other maxima by decreasing excess
   var bright = [], byE = [];
   for (i = 0; i < flat.length; i++) {
      var fl = flat[i];
      bright.push({ x: Math.round(fl.cx), y: Math.round(fl.cy), cx: fl.cx, cy: fl.cy, e: fl.top - F.sky, bg: F.sky, sat: true, rs: fl.rs, plat: fl.n, top: fl.top });
   }
   for (i = 0; i < all.length; i++) if (all[i].e >= P.brightSigma * F.sig) byE.push(all[i]);
   byE.sort(function (a, b) { return b.e - a.e; });
   for (i = 0, k = 0; i < byE.length && k < 4 * P.maxStars; i++) {
      var s = byE[i], sn = { x: s.x, y: s.y, cx: s.x, cy: s.y, e: s.e, bg: s.bg, sat: false, rs: 0, plat: 0 };
      if (within(bright, s.x, s.y)) continue;
      if (s.m >= 0.85 * satLevel) {
         var pl = US_plateau(A, W, H, s.x, s.y, 0.97, 300);
         sn.sat = pl.n >= 3; sn.plat = pl.n; sn.rs = Math.sqrt(pl.n / Math.PI); sn.cx = pl.cx; sn.cy = pl.cy; sn.top = pl.top;
         if (within(bright, sn.cx, sn.cy)) continue;
      }
      bright.push(sn); k++;
   }
   for (i = 0; i < bright.length; i++) {
      var st = bright[i];
      var rap = Math.max(3 * FW, st.rs + 2 * FW), bga = US_annulusMedian(A, W, H, st.cx, st.cy, rap + 4, rap + 12, 2000);
      st.bg = bga === bga ? bga : st.bg;
      st.flux = US_aperture(A, W, H, st.cx, st.cy, rap, st.bg);
      if (st.sat) {
         var Is = (st.top - st.bg), fm = Math.PI * al * al * Is * Math.pow(1 + st.rs * st.rs / (al * al), BE) / Math.max(BE - 1, 0.5);
         st.flux = Math.max(st.flux, fm);
      }
      st.rc = Math.max(st.rs + 1.5 * FW, 2 * FW);
   }
   bright.sort(function (a, b) { return b.flux - a.flux; });
   if (bright.length > P.maxStars) bright.length = P.maxStars;
   for (i = 0; i < bright.length; i++) bright[i].id = i;
   return { all: all, bright: bright, fw: FW, be: BE, alpha: al, satLevel: satLevel, satCut: satCut, nSee: fw.length, nFlat: flat.length };
}

// ---------------------------------------------------------------------------
// Spike pattern of the frame
// ---------------------------------------------------------------------------

// Ring excess of one star: on rings r0, r0 + dr, ... < r1 at nA angles, d = A(r, phi) - mean of A at the same radius
// and phi +- arc / r (bilinear samples): the spikes stand out, the halo and smooth nebula cancel.  Per ring d is divided
// by its robust sd over the angles and clipped to +-3 (field stars, which cross few rings, weigh little); the rings are
// summed and the sum divided by sqrt(rings) (unit noise per angle).  Returns Float64Array(nA) or null.
function US_ringExcess(A, W, H, cx, cy, r0, r1, dr, nA, arc) {
   var p = new Float64Array(nA), d = new Float64Array(nA), sc = new Float64Array(nA), cs = new Float64Array(nA), sn = new Float64Array(nA), nr = 0, i, r;
   for (i = 0; i < nA; i++) { cs[i] = Math.cos(2 * Math.PI * i / nA); sn[i] = Math.sin(2 * Math.PI * i / nA); }
   for (r = r0; r < r1; r += dr) {
      var da = arc / r, ca = Math.cos(da), sa = Math.sin(da), ok = 0;
      for (i = 0; i < nA; i++) {
         var ux = cs[i], uy = sn[i];
         var c = US_bil(A, W, H, cx + r * ux, cy + r * uy);
         var f1 = US_bil(A, W, H, cx + r * (ux * ca - uy * sa), cy + r * (ux * sa + uy * ca));
         var f2 = US_bil(A, W, H, cx + r * (ux * ca + uy * sa), cy + r * (-ux * sa + uy * ca));
         var v = c - 0.5 * (f1 + f2);
         d[i] = v;
         if (v === v) sc[ok++] = v;
      }
      if (ok < 0.8 * nA) continue;
      var md = US_median(sc, ok);
      for (i = 0; i < ok; i++) sc[i] = Math.abs(sc[i] - md);
      var sd = 1.4826 * US_median(sc, ok);
      if (!(sd > 0)) continue;
      for (i = 0; i < nA; i++) {
         var z = d[i] === d[i] ? (d[i] - md) / sd : 0;
         p[i] += z > 3 ? 3 : (z < -3 ? -3 : z);
      }
      nr++;
   }
   if (nr < 5) return null;
   var f = 1 / Math.sqrt(nr);
   for (i = 0; i < nA; i++) p[i] *= f;
   return p;
}

// Spike pattern from the summed ring-excess profile (nA bins over 360 deg, unit noise per bin).  For each candidate
// number of arms n the profile is folded modulo 360 / n deg, smoothed over 3 bins, and its peak measured in robust sd of
// the fold; the n with the highest score wins if it reaches zMin.  Each arm is then placed at the highest point of the
// unfolded profile (smoothed over 3 bins) within +-1.5 deg of its nominal angle, refined by a parabola.
// Returns {n, z, scores: {n: z}, arms: [deg], armZ: []} (n = 0: no spikes).
function US_spikePattern(prof, nA, cands, zMin) {
   var sm = new Float64Array(nA), i, m, best = { n: 0, z: -Infinity, b: 0 }, scores = {};
   for (i = 0; i < nA; i++) sm[i] = (prof[(i + nA - 1) % nA] + prof[i] + prof[(i + 1) % nA]) / 3;
   for (var c = 0; c < cands.length; c++) {
      var n = cands[c], per = nA / n;
      if (per !== Math.floor(per)) continue;
      var Fd = new Float64Array(per), Fs = new Float64Array(per), hw = Math.round(0.75 * nA / 360);
      for (i = 0; i < per; i++) for (m = 0; m < n; m++) Fd[i] += prof[i + m * per];
      for (i = 0; i < per; i++) {   // box of 1.5 deg: the arms of a fold spread over a degree or two
         var sfd = 0;
         for (var q = -hw; q <= hw; q++) sfd += Fd[(i + q + per) % per];
         Fs[i] = sfd / (2 * hw + 1);
      }
      // level and noise from the half of the fold farthest from the peak (the arms' near-core parts are broad in
      // angle and would inflate a noise taken over the whole fold)
      var bi = 0, far = [];
      for (i = 1; i < per; i++) if (Fs[i] > Fs[bi]) bi = i;
      for (i = 0; i < per; i++) { var dd = Math.abs(i - bi); if (Math.min(dd, per - dd) > per / 4) far.push(Fs[i]); }
      var fa = new Float64Array(far), med = US_medianCopy(fa, fa.length), sd = US_madSigma(fa, fa.length, med) + 1e-12;
      var z = (Fs[bi] - med) / sd;
      scores[n] = z;
      if (z > best.z) best = { n: n, z: z, b: bi };
   }
   if (!(best.z >= zMin)) return { n: 0, z: best.z, scores: scores, arms: [], armZ: [] };
   var medP = US_medianCopy(sm, nA), sdP = US_madSigma(sm, nA, medP) + 1e-12, arms = [], armZ = [], win = Math.round(1.5 * nA / 360);
   for (m = 0; m < best.n; m++) {
      var c0 = best.b + m * nA / best.n, bi2 = c0;
      for (i = c0 - win; i <= c0 + win; i++) if (sm[(i + nA) % nA] > sm[(bi2 + nA) % nA]) bi2 = i;
      var y0 = sm[(bi2 - 1 + nA) % nA], y1 = sm[(bi2 + nA) % nA], y2 = sm[(bi2 + 1 + nA) % nA], den = y0 - 2 * y1 + y2, off = 0;
      if (den < 0) off = US_clip(0.5 * (y0 - y2) / den, -0.5, 0.5);
      arms.push((((bi2 + off) * 360 / nA) % 360 + 360) % 360);
      armZ.push((y1 - medP) / sdP);
   }
   return { n: best.n, z: best.z, scores: scores, arms: arms, armZ: armZ };
}

// ---------------------------------------------------------------------------
// Arm geometry and pixels
// ---------------------------------------------------------------------------

// Pixels with rho = (x - cx, y - cy).u in [rhoMin, rhoMax] and |t| = |(x - cx, y - cy).n| <= hw, row by row:
// fn(index, x, y, rho, t).  u = (ux, uy) is the arm's unit vector, n = (-uy, ux).
function US_bandScan(cx, cy, ux, uy, rhoMin, rhoMax, hw, W, H, fn) {
   var nx = -uy, ny = ux, e;
   var px = [cx + rhoMin * ux + hw * nx, cx + rhoMax * ux + hw * nx, cx + rhoMax * ux - hw * nx, cx + rhoMin * ux - hw * nx];
   var py = [cy + rhoMin * uy + hw * ny, cy + rhoMax * uy + hw * ny, cy + rhoMax * uy - hw * ny, cy + rhoMin * uy - hw * ny];
   var ymin = Math.max(0, Math.ceil(Math.min(py[0], py[1], py[2], py[3]))), ymax = Math.min(H - 1, Math.floor(Math.max(py[0], py[1], py[2], py[3])));
   for (var y = ymin; y <= ymax; y++) {
      var xa = Infinity, xb = -Infinity;
      for (e = 0; e < 4; e++) {
         var x1 = px[e], y1 = py[e], x2 = px[(e + 1) & 3], y2 = py[(e + 1) & 3];
         if ((y1 <= y && y <= y2) || (y2 <= y && y <= y1)) {
            if (y1 === y2) { xa = Math.min(xa, x1, x2); xb = Math.max(xb, x1, x2); }
            else { var xi = x1 + (y - y1) * (x2 - x1) / (y2 - y1); if (xi < xa) xa = xi; if (xi > xb) xb = xi; }
         }
      }
      if (xa > xb) continue;
      var x0 = Math.max(0, Math.ceil(xa - 1e-9)), x9 = Math.min(W - 1, Math.floor(xb + 1e-9)), dy = y - cy, o = y * W;
      for (var x = x0; x <= x9; x++) {
         var dx = x - cx, rho = dx * ux + dy * uy, t = dx * nx + dy * ny;
         if (rho < rhoMin || rho > rhoMax || t < -hw || t > hw) continue;
         fn(o + x, x, y, rho, t);
      }
   }
}

// The pixels of one arm of a star, sorted by radial bin (1 px of radius r from (cx, cy)): r in [r0, r1), arc offset
// s = r atan2(t, rho) from the arm's direction phi with |s| <= min(smax, sFrac r) (near the core the flanks stay clear
// of the neighbouring arms).  Pixels without data, at or above F.satCut or excluded by excl(x, y) are left out.
// Returns {r0, nb, start (Int32Array nb + 1), idx (Int32Array), r, s (Float32Array)}.
function US_armPixels(F, cx, cy, phi, r0, r1, smax, sFrac, excl) {
   var ux = Math.cos(phi), uy = Math.sin(phi), A = F.A, sat = F.satCut, I = [], R = [], S = [];
   var rhoMin = r0 > smax ? Math.sqrt(r0 * r0 - smax * smax) : 0.5;
   US_bandScan(cx, cy, ux, uy, rhoMin, r1, smax, F.W, F.H, function (i, x, y, rho, t) {
      if (rho <= 0) return;
      var r = Math.sqrt(rho * rho + t * t);
      if (r < r0 || r >= r1) return;
      var s = r * Math.atan2(t, rho), sm = Math.min(smax, sFrac * r);
      if (s > sm || s < -sm) return;
      var v = A[i];
      if (!(v > US_MIN_PIX) || v >= sat) return;
      if (excl && excl(x, y)) return;
      I.push(i); R.push(r); S.push(s);
   });
   var nb = r1 - r0, cnt = new Int32Array(nb + 1), n = I.length, k;
   for (k = 0; k < n; k++) cnt[Math.floor(R[k]) - r0 + 1]++;
   for (k = 0; k < nb; k++) cnt[k + 1] += cnt[k];
   var pos = new Int32Array(nb);
   for (k = 0; k < nb; k++) pos[k] = cnt[k];
   var idx = new Int32Array(n), rr = new Float32Array(n), ss = new Float32Array(n);
   for (k = 0; k < n; k++) { var b = Math.floor(R[k]) - r0, p = pos[b]++; idx[p] = I[k]; rr[p] = R[k]; ss[p] = S[k]; }
   return { r0: r0, nb: nb, start: cnt, idx: idx, r: rr, s: ss };
}

// The pixels and bin fits of every arm of one star (radii st.rIn .. r1 - 1).  g = {smax, sFrac, sCore, quad};
// excl(x, y) or null.  Returns {pix: [per arm], fit: [per arm]}.
function US_starArms(F, st, arms, XB, g, r1, wantShift, excl) {
   var out = { pix: [], fit: [] };
   for (var j = 0; j < arms.length; j++) {
      var pix = US_armPixels(F, st.cx, st.cy, arms[j].phi, st.rIn, r1, g.smax, g.sFrac, excl);
      out.pix.push(pix);
      out.fit.push(US_binFit(F, pix, XB, wantShift, g.sCore, 4, g.quad));
   }
   return out;
}

// ---------------------------------------------------------------------------
// Cross profile of the spikes (across the arm): tables of values at s = (k - half) h, unit integral, by radial band.
// ---------------------------------------------------------------------------
function US_xGauss(sd, h, half) {
   var v = new Float64Array(2 * half + 1), k, t = 0;
   for (k = 0; k <= 2 * half; k++) { var s = (k - half) * h; v[k] = Math.exp(-0.5 * s * s / (sd * sd)); t += v[k] * h; }
   for (k = 0; k <= 2 * half; k++) v[k] /= t;
   return US_xTable(v, h, half);
}
function US_xTable(v, h, half) {
   var d = new Float64Array(2 * half + 1), k;
   for (k = 1; k < 2 * half; k++) d[k] = (v[k + 1] - v[k - 1]) / (2 * h);
   var ext = 0;
   for (k = 0; k <= 2 * half; k++) if (v[k] > 1e-3 * v[half]) ext = Math.max(ext, Math.abs(k - half) * h);
   return { v: v, d: d, h: h, half: half, ext: ext };
}
function US_xAt(X, s) {
   var u = s / X.h + X.half, k = Math.floor(u);
   if (k < 0 || k >= 2 * X.half) return 0;
   var f = u - k;
   return X.v[k] + f * (X.v[k + 1] - X.v[k]);
}
function US_xDerAt(X, s) {
   var u = s / X.h + X.half, k = Math.floor(u);
   if (k < 0 || k >= 2 * X.half) return 0;
   var f = u - k;
   return X.d[k] + f * (X.d[k + 1] - X.d[k]);
}
// Banded profile: XB = {edges: [r], tabs: [X]} with tabs[i] for edges[i] <= r < edges[i + 1]; between band centres
// (geometric) the two tables are blended linearly in log r.
function US_xBandsAt(XB, r) {
   var n = XB.tabs.length, i;
   if (n === 1) return { a: XB.tabs[0], b: null, f: 0 };
   var lr = Math.log(Math.max(r, 1));
   for (i = 0; i < n - 1; i++) if (lr < XB.lc[i + 1]) break;
   if (i === 0 && lr <= XB.lc[0]) return { a: XB.tabs[0], b: null, f: 0 };
   if (i >= n - 1) return { a: XB.tabs[n - 1], b: null, f: 0 };
   return { a: XB.tabs[i], b: XB.tabs[i + 1], f: (lr - XB.lc[i]) / (XB.lc[i + 1] - XB.lc[i]) };
}
function US_xBands(edges, tabs) {
   var lc = [], i;
   for (i = 0; i < tabs.length; i++) {
      var a = Math.max(edges[i], 1), b = edges[i + 1] === Infinity ? 2 * a : edges[i + 1];
      lc.push(0.5 * (Math.log(a) + Math.log(b)));
   }
   return { edges: edges, tabs: tabs, lc: lc };
}
function US_xEval(XB, r, s) {
   var q = US_xBandsAt(XB, r), v = US_xAt(q.a, s);
   return q.b ? v + q.f * (US_xAt(q.b, s) - v) : v;
}
function US_xDerEval(XB, r, s) {
   var q = US_xBandsAt(XB, r), v = US_xDerAt(q.a, s);
   return q.b ? v + q.f * (US_xDerAt(q.b, s) - v) : v;
}
function US_xExt(XB) { var e = 0; for (var i = 0; i < XB.tabs.length; i++) e = Math.max(e, XB.tabs[i].ext); return e; }

// ---------------------------------------------------------------------------
// Line flux of an arm, radial bin by radial bin
// ---------------------------------------------------------------------------

// Least squares per radial bin of the arm's pixels: v = b0 + b1 s + b2 (r - rb) + b3 q + A X(s) [+ B X'(s)],
// q = (s / 10)^2, rb the bin centre, X the cross profile at that radius.  The flanks at the same radius carry the
// background (the star's halo, nebula) with its slope and curvature across the arm; A X is the spike.  The curvature
// matters: a broad structure along the arm (a filament, a lopsided halo near the core) is not a straight line across
// it and would be read as spike flux.  Free in every 1-px bin it costs a factor 1.4 in the noise of A, but it changes
// slowly with radius: quad = 2 fits it per bin, takes its weighted mean over +-max(3, r / 8) bins and refits every bin
// with it fixed; quad = 1 leaves it free in every bin; quad = 0 leaves it out.  Each fit: a first pass, then a second
// without the pixels beyond clipK robust sd of the first one's residuals (field stars, hot pixels, crossing spikes).
// A bin needs 3 pixels on each side beyond sCore.
// Returns {A, sA, B, sB, b0, b1, b2, b3, sd, n} (Float64Arrays over the bins; A = NaN where no fit).
function US_binFit(F, pix, XB, wantShift, sCore, clipK, quad) {
   if (quad !== 2) return US_binFitQ(F, pix, XB, wantShift, sCore, clipK, !!quad, null);
   var f1 = US_binFitQ(F, pix, XB, wantShift, sCore, clipK, true, null), nb = pix.nb, b;
   var cw = new Float64Array(nb + 1), cq = new Float64Array(nb + 1), q = new Float64Array(nb);
   for (b = 0; b < nb; b++) {
      var w = f1.sb3[b] > 0 ? 1 / (f1.sb3[b] * f1.sb3[b]) : 0;
      cw[b + 1] = cw[b] + w; cq[b + 1] = cq[b] + (w > 0 ? w * f1.b3[b] : 0);
   }
   for (b = 0; b < nb; b++) {
      var hw = Math.max(3, Math.round((pix.r0 + b + 0.5) / 8)), lo = Math.max(0, b - hw), hi = Math.min(nb - 1, b + hw);
      var sw = cw[hi + 1] - cw[lo];
      q[b] = sw > 0 ? (cq[hi + 1] - cq[lo]) / sw : 0;
   }
   return US_binFitQ(F, pix, XB, wantShift, sCore, clipK, false, q);
}
// One pass of bin fits: with a free curvature term (quad true) or a fixed one (fixQ: per bin, or null for none).
function US_binFitQ(F, pix, XB, wantShift, sCore, clipK, quad, fixQ) {
   // basis per pixel: 1, s, r - rb, [q], X, [X']
   var nb = pix.nb, iQ = quad ? 3 : -1, iA = quad ? 4 : 3, iB = iA + 1, np = iA + 1 + (wantShift ? 1 : 0), NS = 6, b, k, a, c;
   var out = { A: new Float64Array(nb), sA: new Float64Array(nb), B: new Float64Array(nb), sB: new Float64Array(nb),
               b0: new Float64Array(nb), b1: new Float64Array(nb), b2: new Float64Array(nb), b3: new Float64Array(nb),
               sb3: new Float64Array(nb), sd: new Float64Array(nb), n: new Int32Array(nb) };
   var N = new Float64Array(NS * NS), rhs = new Float64Array(NS), f = new Float64Array(NS), maxn = 0, A = F.A;
   for (b = 0; b < nb; b++) maxn = Math.max(maxn, pix.start[b + 1] - pix.start[b]);
   var use = new Uint8Array(maxn), res = new Float64Array(maxn), off = new Float64Array(maxn), basis = new Float64Array(maxn * NS);
   for (b = 0; b < nb; b++) {
      out.A[b] = NaN; out.sA[b] = NaN; out.B[b] = NaN; out.sB[b] = NaN; out.sb3[b] = NaN;
      var k0 = pix.start[b], n = pix.start[b + 1] - k0, nl = 0, nr = 0;
      if (n < 3 * np) continue;
      for (k = 0; k < n; k++) { var sk = pix.s[k0 + k]; if (sk < -sCore) nl++; else if (sk > sCore) nr++; }
      if (nl < 3 || nr < 3) continue;
      var rb = pix.r0 + b + 0.5, sol = null, L = null, nu = n, sd = 0, fq = fixQ ? fixQ[b] : 0;
      for (k = 0; k < n; k++) {
         var s = pix.s[k0 + k], r = pix.r[k0 + k], o = k * NS;
         basis[o] = 1; basis[o + 1] = s; basis[o + 2] = r - rb;
         if (quad) basis[o + iQ] = 0.01 * s * s;
         basis[o + iA] = US_xEval(XB, r, s);
         if (wantShift) basis[o + iB] = US_xDerEval(XB, r, s);
         off[k] = A[pix.idx[k0 + k]] - fq * 0.01 * s * s;
         use[k] = 1;
      }
      for (var pass = 0; pass < 2; pass++) {
         for (a = 0; a < NS * NS; a++) N[a] = 0;
         for (a = 0; a < NS; a++) rhs[a] = 0;
         nu = 0;
         for (k = 0; k < n; k++) {
            if (!use[k]) continue;
            var v = off[k], ob = k * NS;
            for (a = 0; a < np; a++) { f[a] = basis[ob + a]; rhs[a] += f[a] * v; }
            for (a = 0; a < np; a++) for (c = 0; c <= a; c++) N[a * np + c] += f[a] * f[c];
            nu++;
         }
         for (a = 0; a < np; a++) for (c = 0; c < a; c++) N[c * np + a] = N[a * np + c];
         L = US_cholesky(N, np);
         if (!L) { sol = null; break; }
         sol = US_cholSolve(L, np, rhs);
         var rss = 0;
         for (k = 0; k < n; k++) {
            var ob2 = k * NS, mod = 0;
            for (a = 0; a < np; a++) mod += sol[a] * basis[ob2 + a];
            res[k] = off[k] - mod;
            if (use[k]) rss += res[k] * res[k];
         }
         if (pass === 0) {
            var tmp = new Float64Array(n);
            for (k = 0; k < n; k++) tmp[k] = Math.abs(res[k]);
            sd = Math.max(1.4826 * US_median(tmp, n), 0.5 * F.sig);
            for (k = 0; k < n; k++) use[k] = Math.abs(res[k]) <= clipK * sd ? 1 : 0;
         } else sd = Math.sqrt(rss / Math.max(1, nu - np));
      }
      if (!sol || nu < 3 * np) continue;
      var dInv = US_invDiag(L, np);
      out.A[b] = sol[iA]; out.sA[b] = sd * Math.sqrt(dInv[iA]);
      if (wantShift) { out.B[b] = sol[iB]; out.sB[b] = sd * Math.sqrt(dInv[iB]); }
      out.b0[b] = sol[0]; out.b1[b] = sol[1]; out.b2[b] = sol[2]; out.sd[b] = sd; out.n[b] = nu;
      if (quad) { out.b3[b] = sol[iQ]; out.sb3[b] = sd * Math.sqrt(dInv[iQ]); } else out.b3[b] = fq;
   }
   return out;
}

// ---------------------------------------------------------------------------
// Star centres and arm angles from the spikes themselves
// ---------------------------------------------------------------------------

// For each star of the set and each arm, radial segments (length max(16, r / 4)) of the bin fits with the shift term
// give the spike's offset s0 = -sum B / sum A from the arm line through the current centre, at the segment's mean
// radius rho (segments of at least 4 bins with sum A at least o.zSeg sd and |s0| < sCore / 2; error of s0 with a floor
// o.eFloor px added in quadrature, so that a few segments with tiny formal errors cannot pin the solution).
// s0 = d_k . n_j + rho dphi_j (d_k the centre error of star k, dphi_j the angle error of arm j, shared by all the stars
// of the frame) is solved by weighted least squares with Huber weights (2.5 sd) and priors per round (d ~ 2 px,
// dphi ~ 0.5 deg, opposite arms turning alike within 0.2 deg); a star's centre moves only when it has at least 3
// segments on at least two non-parallel arms.  Up to o.rounds rounds, until the centres move less than 0.02 px.
// stars: [{cx, cy, rIn, rGeo}]; arms: [{phi}] (updated in place).  Returns the rounds' reports
// [{obs, maxShift, maxTurn, used, moves, turns, seg}].
function US_geometry(F, stars, arms, XB, o, log) {
   var nS = stars.length, nA = arms.length, report = [], round, k, j, b;
   for (round = 0; round < o.rounds; round++) {
      var obs = [];
      for (k = 0; k < nS; k++) {
         var st = stars[k], sa = US_starArms(F, st, arms, XB, o, st.rGeo, true, o.excl ? function (x, y) { return o.excl(x, y, st.id); } : null);
         for (j = 0; j < nA; j++) {
            var pix = sa.pix[j], bf = sa.fit[j];
            var r = st.rIn;
            while (r < st.rGeo) {
               var len = Math.max(16, Math.round(0.25 * r)), r9 = Math.min(st.rGeo, r + len), SA = 0, SB = 0, vA = 0, vB = 0, SR = 0, nb = 0;
               for (b = r - pix.r0; b < r9 - pix.r0; b++) {
                  if (!(bf.A[b] === bf.A[b]) || !(bf.B[b] === bf.B[b])) continue;
                  SA += bf.A[b]; SB += bf.B[b]; vA += bf.sA[b] * bf.sA[b]; vB += bf.sB[b] * bf.sB[b]; SR += (pix.r0 + b + 0.5) * bf.A[b]; nb++;
               }
               if (nb >= 4 && SA > o.zSeg * Math.sqrt(vA)) {
                  var s0 = -SB / SA, e = Math.sqrt(vB + s0 * s0 * vA) / SA;
                  if (Math.abs(s0) < 0.5 * o.sCore) obs.push({ k: k, j: j, rho: SR / SA, s0: s0, e: Math.sqrt(e * e + o.eFloor * o.eFloor), z: SA / Math.sqrt(vA) });
               }
               r = r9;
            }
         }
      }
      // weighted least squares: unknowns d_k (2 nS) then dphi_j (nA).  Priors per round: d ~ 2 px, dphi ~ 0.5 deg;
      // opposite arms (n even) tied to turn alike within 0.2 deg (one straight spike through the star).
      var n = 2 * nS + nA, wts = [], it, sol = null, sdD = 2, sdP = 0.5 * Math.PI / 180, sdT = 0.2 * Math.PI / 180;
      for (b = 0; b < obs.length; b++) wts.push(1);
      for (it = 0; it < 4; it++) {
         var N = new Float64Array(n * n), rhs = new Float64Array(n);
         for (k = 0; k < nS; k++) { N[(2 * k) * n + 2 * k] += 1 / (sdD * sdD); N[(2 * k + 1) * n + 2 * k + 1] += 1 / (sdD * sdD); }
         for (j = 0; j < nA; j++) N[(2 * nS + j) * n + 2 * nS + j] += 1 / (sdP * sdP);
         if (nA % 2 === 0) for (j = 0; j < nA / 2; j++) {
            var ja = 2 * nS + j, jb = 2 * nS + j + nA / 2, wt = 1 / (sdT * sdT);
            N[ja * n + ja] += wt; N[jb * n + jb] += wt; N[ja * n + jb] -= wt; N[jb * n + ja] -= wt;
         }
         for (b = 0; b < obs.length; b++) {
            var q = obs[b], ph = arms[q.j].phi, nx = -Math.sin(ph), ny = Math.cos(ph), w = wts[b] / (q.e * q.e);
            var ix = [2 * q.k, 2 * q.k + 1, 2 * nS + q.j], vx = [nx, ny, q.rho], a1, a2;
            for (a1 = 0; a1 < 3; a1++) { rhs[ix[a1]] += w * vx[a1] * q.s0; for (a2 = 0; a2 < 3; a2++) N[ix[a1] * n + ix[a2]] += w * vx[a1] * vx[a2]; }
         }
         sol = US_solveSPD(N, n, rhs);
         if (!sol) break;
         for (b = 0; b < obs.length; b++) {
            var q2 = obs[b], ph2 = arms[q2.j].phi, pr = sol[2 * q2.k] * -Math.sin(ph2) + sol[2 * q2.k + 1] * Math.cos(ph2) + q2.rho * sol[2 * nS + q2.j];
            var z = Math.abs(q2.s0 - pr) / q2.e;
            wts[b] = z <= 2.5 ? 1 : 2.5 / z;
         }
      }
      if (!sol) break;
      // a star's centre moves only when its segments lie on at least two non-parallel arms
      var maxd = 0, maxp = 0, used = [], axes = [], moves = [];
      for (k = 0; k < nS; k++) { used.push(0); axes.push([]); }
      for (b = 0; b < obs.length; b++) {
         used[obs[b].k]++;
         var ax = axes[obs[b].k], phb = arms[obs[b].j].phi, newAx = true;
         for (var t = 0; t < ax.length; t++) if (Math.abs(Math.sin(ax[t] - phb)) < 0.5) newAx = false;
         if (newAx) ax.push(phb);
      }
      for (k = 0; k < nS; k++) {
         stars[k].geoSeg = used[k];
         if (used[k] < 3 || axes[k].length < 2) continue;
         stars[k].cx += sol[2 * k]; stars[k].cy += sol[2 * k + 1]; stars[k].geoOK = true;
         maxd = Math.max(maxd, Math.sqrt(sol[2 * k] * sol[2 * k] + sol[2 * k + 1] * sol[2 * k + 1]));
         moves.push([k, +sol[2 * k].toFixed(3), +sol[2 * k + 1].toFixed(3)]);
      }
      for (j = 0; j < nA; j++) { arms[j].phi += sol[2 * nS + j]; maxp = Math.max(maxp, Math.abs(sol[2 * nS + j])); }
      report.push({ obs: obs.length, maxShift: maxd, maxTurn: maxp * 180 / Math.PI, used: used, moves: moves,
                    turns: arms.map(function (q, jj) { return +(sol[2 * nS + jj] * 180 / Math.PI).toFixed(4); }),
                    seg: obs.map(function (q3) { return [q3.k, q3.j, +q3.rho.toFixed(1), +q3.s0.toFixed(3), +q3.e.toFixed(3), +q3.z.toFixed(1)]; }) });
      if (log) log("geometry round " + (round + 1) + ": " + obs.length + " segments, centres moved up to " + maxd.toFixed(2) +
                   " px, arms turned up to " + (maxp * 180 / Math.PI).toFixed(3) + " deg");
      if (maxd < 0.02 && maxp < 2e-5) break;
   }
   return report;
}

// ---------------------------------------------------------------------------
// Templates: A_kj(r) = a_k P_j(r)
// ---------------------------------------------------------------------------

// Rank-one fit of the arm profiles (profs[k] = {r0, nb, arms: [{A, sA}]} or null): A_kj(r) = a_k P_j(r), robust.
// The templates start as the weighted median over the stars of A_kj(r) / a0_k (weights (a0_k / sA)^2): one star's
// field star or filament on an arm cannot make the starting shape.  Then alternating weighted least squares for the
// amplitudes and the templates with Huber weights (c = 3) recomputed from the current model before each step.
// Amplitudes scaled so that the largest is 1.  Returns {P: [Float64Array], wP: [Float64Array] (sum of weights =
// 1 / variance), a: Float64Array, chi2: Float64Array (per star, reduced), nUsed: Int32Array}.
function US_template(profs, a0, nArms, nR, iters) {
   var nS = profs.length, k, j, b, it, a = new Float64Array(nS), P = [], wP = [], hub = [];
   for (k = 0; k < nS; k++) a[k] = a0[k];
   for (j = 0; j < nArms; j++) { P.push(new Float64Array(nR)); wP.push(new Float64Array(nR)); }
   for (k = 0; k < nS; k++) {
      var hk = [];
      for (j = 0; j < nArms; j++) hk.push(profs[k] ? new Float64Array(profs[k].nb) : null);
      hub.push(hk);
   }
   function huber() {
      for (var k1 = 0; k1 < nS; k1++) {
         var p1 = profs[k1];
         if (!p1) continue;
         for (var j1 = 0; j1 < nArms; j1++) {
            var A1 = p1.arms[j1].A, s1 = p1.arms[j1].sA, h1 = hub[k1][j1];
            for (var b1 = 0; b1 < p1.nb; b1++) {
               var r1 = p1.r0 + b1;
               if (r1 >= nR || !(A1[b1] === A1[b1]) || !(s1[b1] > 0)) { h1[b1] = 0; continue; }
               var z1 = Math.abs(A1[b1] - a[k1] * P[j1][r1]) / s1[b1];
               h1[b1] = z1 <= 3 ? 1 : 3 / z1;
            }
         }
      }
   }
   // starting templates: weighted medians over the stars
   for (j = 0; j < nArms; j++) {
      var vals = [], wts = [];
      for (b = 0; b < nR; b++) { vals.push([]); wts.push([]); }
      for (k = 0; k < nS; k++) {
         var p0 = profs[k];
         if (!p0 || !(a[k] > 0)) continue;
         var A0 = p0.arms[j].A, s0 = p0.arms[j].sA;
         for (b = 0; b < p0.nb; b++) {
            var r0 = p0.r0 + b;
            if (r0 >= nR || !(A0[b] === A0[b]) || !(s0[b] > 0)) continue;
            vals[r0].push(A0[b] / a[k]); wts[r0].push(a[k] * a[k] / (s0[b] * s0[b]));
         }
      }
      for (b = 0; b < nR; b++) {
         var nv = vals[b].length;
         P[j][b] = nv ? US_wmedian(vals[b], wts[b], nv) : 0;
      }
   }
   for (it = 0; it < iters; it++) {
      // amplitudes
      huber();
      var amax = 0;
      for (k = 0; k < nS; k++) {
         var pk2 = profs[k];
         if (!pk2) continue;
         var nn = 0, dd = 0;
         for (j = 0; j < nArms; j++) {
            var A2 = pk2.arms[j].A, s2 = pk2.arms[j].sA, h2 = hub[k][j];
            for (b = 0; b < pk2.nb; b++) {
               var r2 = pk2.r0 + b;
               if (!(h2[b] > 0)) continue;
               var w2 = h2[b] / (s2[b] * s2[b]);
               nn += w2 * P[j][r2] * A2[b]; dd += w2 * P[j][r2] * P[j][r2];
            }
         }
         a[k] = dd > 0 ? nn / dd : 0;
         if (a[k] > amax) amax = a[k];
      }
      if (amax > 0) {
         for (k = 0; k < nS; k++) a[k] /= amax;
         for (j = 0; j < nArms; j++) for (b = 0; b < nR; b++) P[j][b] *= amax;
      }
      // templates
      huber();
      for (j = 0; j < nArms; j++) {
         var num = new Float64Array(nR), den = new Float64Array(nR);
         for (k = 0; k < nS; k++) {
            var pk = profs[k];
            if (!pk || !(a[k] > 0)) continue;
            var Aj = pk.arms[j].A, sj = pk.arms[j].sA, hj = hub[k][j];
            for (b = 0; b < pk.nb; b++) {
               if (!(hj[b] > 0)) continue;
               var r = pk.r0 + b, w = hj[b] / (sj[b] * sj[b]);
               num[r] += w * a[k] * Aj[b]; den[r] += w * a[k] * a[k];
            }
         }
         for (b = 0; b < nR; b++) { P[j][b] = den[b] > 0 ? num[b] / den[b] : 0; wP[j][b] = den[b]; }
      }
   }
   var chi2 = new Float64Array(nS), nUsed = new Int32Array(nS);
   for (k = 0; k < nS; k++) {
      var pk4 = profs[k];
      if (!pk4) continue;
      var c2 = 0, nc = 0;
      for (j = 0; j < nArms; j++) {
         var A4 = pk4.arms[j].A, s4 = pk4.arms[j].sA;
         for (b = 0; b < pk4.nb; b++) {
            var r4 = pk4.r0 + b;
            if (r4 >= nR || !(A4[b] === A4[b]) || !(s4[b] > 0)) continue;
            var z4 = (A4[b] - a[k] * P[j][r4]) / s4[b];
            c2 += z4 * z4; nc++;
         }
      }
      chi2[k] = nc > 0 ? c2 / nc : NaN; nUsed[k] = nc;
   }
   return { P: P, wP: wP, a: a, chi2: chi2, nUsed: nUsed };
}

// Bridges the gaps of a template: the radii where its weight falls below 0.1 x the running median of the weights
// (half window max(25, r / 6)).  There the brightest star, which makes nearly all of the template elsewhere, is masked by
// a field star on its arm, and what is left is the noise of the fainter stars: steps of the model and dark or bright
// marks on the brightest star's arms.  The gap gets the line between the weighted means of the 4 good bins on either
// side (linear in the logarithm: spikes fade about exponentially), with 0.1 x the running weight.  Returns {P, w, n: bins bridged}.
function US_bridge(P, w) {
   var n = P.length, Q = new Float64Array(n), v = new Float64Array(n), bad = new Uint8Array(n), ref = new Float64Array(n), r, i, nBad = 0;
   var buf = new Float64Array(n);
   for (r = 0; r < n; r++) {
      var h = Math.max(25, Math.round(r / 6)), m = 0;
      for (i = Math.max(0, r - h); i <= Math.min(n - 1, r + h); i++) if (w[i] > 0) buf[m++] = w[i];
      ref[r] = m ? US_medianCopy(buf, m) : 0;
      Q[r] = P[r]; v[r] = w[r];
      if (m > 8 && w[r] < 0.1 * ref[r]) { bad[r] = 1; nBad++; }
   }
   function side(r0, dir) {
      var sw = 0, sp = 0, sr = 0, c = 0;
      for (var q = r0; q >= 0 && q < n && c < 4 && Math.abs(q - r0) < 12; q += dir) if (!bad[q] && w[q] > 0) { sw += w[q]; sp += w[q] * P[q]; sr += w[q] * q; c++; }
      return c ? { p: sp / sw, r: sr / sw } : null;
   }
   for (r = 0; r < n; r++) {
      if (!bad[r]) continue;
      var e = r;
      while (e + 1 < n && bad[e + 1]) e++;
      var a = side(r - 1, -1), b = side(e + 1, 1);
      if (a && b) for (i = r; i <= e; i++) { Q[i] = US_between(a, b, i); v[i] = 0.1 * ref[i]; }
      r = e;
   }
   return { P: Q, w: v, n: nBad };
}

// Value at radius r between two points {p, r}: linear in log p when both are positive, linear otherwise.
function US_between(a, b, r) {
   var f = (r - a.r) / (b.r - a.r);
   return a.p > 0 && b.p > 0 ? Math.exp(Math.log(a.p) + f * Math.log(b.p / a.p)) : a.p + f * (b.p - a.p);
}

// The same for one bright star's templates Ps at the radii where the star itself has no measurement (item.arms[j].A not a
// number): its own values on either side tell more than the other stars' template in between.
// Returns new templates.
function US_bridgeOwn(item, Ps) {
   var out = [], j, r, i;
   for (j = 0; j < Ps.length; j++) {
      var P = new Float64Array(Ps[j]), A = item.arms[j].A, r0 = item.r0, n = Math.min(item.nb, P.length - r0);
      for (r = 1; r < n; r++) {
         if (A[r] === A[r]) continue;
         var e = r;
         while (e + 1 < n && !(A[e + 1] === A[e + 1])) e++;
         var a = { p: 0, r: 0 }, b = { p: 0, r: 0 }, ca = 0, cb = 0;
         for (i = 1; i <= 4; i++) {
            if (r - i >= 0 && A[r - i] === A[r - i]) { a.p += Ps[j][r0 + r - i]; a.r += r - i; ca++; }
            if (e + i < n && A[e + i] === A[e + i]) { b.p += Ps[j][r0 + e + i]; b.r += e + i; cb++; }
         }
         if (ca && !cb) { a.p /= ca; for (i = r; i <= e; i++) P[r0 + i] = Math.min(P[r0 + i], a.p); }
         if (ca && cb) {
            a.p /= ca; a.r /= ca; b.p /= cb; b.r /= cb;
            for (i = r; i <= e; i++) P[r0 + i] = US_between(a, b, i);
         }
         r = e;
      }
      out.push(P);
   }
   return out;
}

// Adaptive smoothing of a template P (weights w = 1 / variance per bin, radius = index): at each r the smallest half
// window h (0 .. max(0, r / hDiv)) whose weighted mean has a noise below eta x the local level L(r) (the weighted mean of
// P over +-max(8, r / 8) bins), so that bright parts keep every bin (the beads of narrowband spikes) and faint parts are
// averaged.  The template starts where L first reaches 4 x its noise and ends where L stops reaching zTail x its noise:
// at the last such radius reached from the start without a gap longer than max(24, r / 4) px (the zeros between the
// lobes of a spike are shorter; isolated noise excursions far out are not reached).  zTail below 4 keeps the faint tail
// that a single frame cannot show but a stack of frames does (the tail's noise averages out in the stack, a tail left
// in every frame does not).  Zero beyond, never negative, and zero before the start unless it is the first measured
// radius (then that value inwards).  Returns {P: Float64Array (smoothed), end: last radius, h: Int32Array, first: first
// measured radius, start: first significant radius}.
function US_smoothTemplate(P, w, eta, hDiv, zTail) {
   var n = P.length, out = new Float64Array(n), hh = new Int32Array(n), r, end = -1, started = false;
   var cw = new Float64Array(n + 1), cwp = new Float64Array(n + 1), start = -1;
   zTail = US_num(zTail, 4);
   for (r = 0; r < n; r++) { cw[r + 1] = cw[r] + w[r]; cwp[r + 1] = cwp[r] + w[r] * P[r]; }
   function mean(a, b, c) { a = Math.max(0, a); b = Math.min(n - 1, b); var W = cw[b + 1] - cw[a]; return W > 0 ? (c[b + 1] - c[a]) / W : 0; }
   function wsum(a, b) { a = Math.max(0, a); b = Math.min(n - 1, b); return cw[b + 1] - cw[a]; }
   for (r = 0; r < n; r++) {
      if (!(w[r] > 0) && wsum(r - 3, r + 3) <= 0) continue;
      var hl = Math.max(8, Math.round(r / 8)), Lr = mean(r - hl, r + hl, cwp), Wl = wsum(r - hl, r + hl);
      var zL = Wl > 0 ? Lr * Math.sqrt(Wl) : 0;
      if (!started ? zL >= 4 : zL >= zTail && r - end <= Math.max(24, end / 4)) { if (!started) start = r; end = r; started = true; }
      var hmax = Math.max(0, Math.floor(r / hDiv)), h;
      for (h = 0; h <= hmax; h++) { var Wh = wsum(r - h, r + h); if (Wh > 0 && 1 / Math.sqrt(Wh) <= eta * Math.abs(Lr)) break; }
      if (h > hmax) h = hmax;
      hh[r] = h;
      out[r] = mean(r - h, r + h, cwp);
   }
   for (r = end + 1; r < n; r++) out[r] = 0;
   // spikes only add light: no negative template (it would add a line).  The template is used from where it becomes
   // significant (start); when that is its first measured radius, the value there is carried inwards to the core (the
   // subtraction is tapered by the core edge), otherwise the radii before start keep nothing (near the core of some
   // optics the halo has its own structure along the arms and no spike can be measured there)
   var first = -1;
   for (r = 0; r <= end; r++) { if (out[r] < 0) out[r] = 0; if (first < 0 && w[r] > 0) first = r; }
   var fill = start >= 0 && start - first <= 3 ? out[first] : 0;
   for (r = 0; r < Math.max(start, 0); r++) out[r] = r < first ? fill : (fill > 0 ? out[r] : 0);
   return { P: out, end: end, h: hh, first: first, start: start };
}

// Template value at a real radius (linear between bins; bin b holds radii [b, b + 1), centre b + 0.5).
function US_tplAt(P, r) {
   var u = r - 0.5, b = Math.floor(u);
   if (b < 0) return P[0];
   if (b >= P.length - 1) return 0;
   var f = u - b;
   return P[b] + f * (P[b + 1] - P[b]);
}

// ---------------------------------------------------------------------------
// Field stars left out of the fits
// ---------------------------------------------------------------------------

// Discs around the maxima with an excess of at least minE noise sd that are not on a spike arm of a brighter star
// (the beads of narrowband spikes are maxima too) and not in a bright star's core: radius where a Moffat star of the
// seeing with that excess falls to 2 noise sd, + 1 px, at most 4 fwhm.  The bright stars' cores (rc + fwhm) are discs
// owned by their star.  level(k, j, r), when given (the first-pass templates): the spike's height on the axis of arm j
// of star k; a maximum on an arm that stands more than 1.6 x this height + 8 noise sd above its surroundings is a field
// star lying on the arm, not a bead, and gets its disc (left in, its light passes for the spike's: black dashes beside
// it).  Returns excl(x, y, id, tight): true when (x, y) lies in a disc not owned by star id; tight: smaller discs, to
// where the star falls to 8 noise sd or 0.03 of its excess, at most 2.5 fwhm (in deep stacks of crowded fields the
// others cover the whole arm).
function US_exclusion(F, S, stars, arms, minE, level) {
   var cs = 32, gw = Math.ceil(F.W / cs), gh = Math.ceil(F.H / cs), grid = [], i, k, j, nDisc = 0;
   function add(x, y, r, owner, rt) {
      var d = { x: x, y: y, r2: r * r, t2: rt * rt, owner: owner }, a, b;
      var gx0 = Math.max(0, Math.floor((x - r) / cs)), gx1 = Math.min(gw - 1, Math.floor((x + r) / cs));
      var gy0 = Math.max(0, Math.floor((y - r) / cs)), gy1 = Math.min(gh - 1, Math.floor((y + r) / cs));
      for (b = gy0; b <= gy1; b++) for (a = gx0; a <= gx1; a++) { var key = b * gw + a; (grid[key] || (grid[key] = [])).push(d); }
      nDisc++;
   }
   var fw = S.fw, al = S.alpha, be = S.be, nA = arms.length, ux = [], uy = [];
   for (j = 0; j < nA; j++) { ux.push(Math.cos(arms[j].phi)); uy.push(Math.sin(arms[j].phi)); }
   for (k = 0; k < stars.length; k++) add(stars[k].cx, stars[k].cy, stars[k].rc + fw, stars[k].id, stars[k].rc + fw);
   var nBead = 0, nOn = 0;
   for (i = 0; i < S.all.length; i++) {
      var q = S.all[i];
      if (q.e < minE * F.sig) continue;
      var inCore = false, onArm = false, top = 0;
      for (k = 0; k < stars.length && !inCore && (level || !onArm); k++) {
         var st = stars[k], dx = q.x - st.cx, dy = q.y - st.cy;
         if (dx * dx + dy * dy <= (st.rc + fw) * (st.rc + fw)) { inCore = true; break; }
         if (q.e >= st.e) continue;
         for (j = 0; j < nA; j++) {
            var rho = dx * ux[j] + dy * uy[j], t = -dx * uy[j] + dy * ux[j];
            if (rho > 0 && rho <= st.R && Math.abs(t) <= fw) { onArm = true; if (level) top += level(k, j, rho); break; }
         }
      }
      if (inCore) continue;
      if (onArm && level && q.e > 1.6 * top + 8 * F.sig) { onArm = false; nOn++; }
      if (onArm) { nBead++; continue; }
      var rr = al * Math.sqrt(Math.max(0, Math.pow(q.e / (2 * F.sig), 1 / be) - 1)) + 1;
      var rt = al * Math.sqrt(Math.max(0, Math.pow(Math.min(q.e / (8 * F.sig), 33), 1 / be) - 1)) + 1;
      add(q.x, q.y, Math.min(rr, 4 * fw), -1, Math.min(rt, 2.5 * fw));
   }
   var fn = function (x, y, id, tight) {
      var L = grid[Math.floor(y / cs) * gw + Math.floor(x / cs)];
      if (!L) return false;
      for (var t = 0; t < L.length; t++) {
         var d = L[t];
         if (d.owner !== id && (x - d.x) * (x - d.x) + (y - d.y) * (y - d.y) <= (tight ? d.t2 : d.r2)) return true;
      }
      return false;
   };
   fn.nDisc = nDisc; fn.nBead = nBead; fn.nOn = nOn;
   return fn;
}

// ---------------------------------------------------------------------------
// Cross profile measured on the data
// ---------------------------------------------------------------------------

// For each star with an amplitude a and each arm, the pixels of the fitted bins: e = v - b0 - b1 s - b2 (r - rb) divided
// by the predicted line a P_j(r), weight (a P_j(r) / sd)^2, accumulated by radial band in s bins of h px within +-sInt;
// normalised convolution with a Gaussian of 0.5 px sd, then unit integral.  A band whose central value is noisier than
// 5 % of its peak takes the profile of the nearest band that is not (or the starting profile).  Returns a banded profile
// (US_xBands) with good (per band) and diag ({tot, noise, peak} per band).
function US_measureCross(F, items, arms, Ps, edges, h, sInt, fallback) {
   var nB = edges.length - 1, half = Math.ceil(sInt / h), nb2 = 2 * half + 1, acc = [], wac = [], b, k, j, i;
   for (b = 0; b < nB; b++) { acc.push(new Float64Array(nb2)); wac.push(new Float64Array(nb2)); }
   for (k = 0; k < items.length; k++) {
      var it = items[k];
      if (!(it.a > 0)) continue;
      for (j = 0; j < arms.length; j++) {
         var pix = it.pix[j], bf = it.fit[j];
         if (!pix || !bf) continue;
         for (var bb = 0; bb < pix.nb; bb++) {
            if (!(bf.A[bb] === bf.A[bb])) continue;
            var rb = pix.r0 + bb + 0.5, pv = it.a * US_tplAt(Ps[j], rb), sd = bf.sd[bb];
            if (!(pv > 2 * sd / Math.sqrt(sInt))) continue;
            if (Math.abs(bf.A[bb] - pv) > 4 * bf.sA[bb]) continue;          // not the template's line (a field star on it)
            var w = pv * pv / (sd * sd), band = 0;
            while (band < nB - 1 && rb >= edges[band + 1]) band++;
            for (i = pix.start[bb]; i < pix.start[bb + 1]; i++) {
               var s = pix.s[i];
               if (s < -sInt || s > sInt) continue;
               var e = F.A[pix.idx[i]] - bf.b0[bb] - bf.b1[bb] * s - bf.b2[bb] * (pix.r[i] - rb) - bf.b3[bb] * 0.01 * s * s;
               var q = Math.round(s / h) + half;
               acc[band][q] += w * e / pv; wac[band][q] += w;
            }
         }
      }
   }
   // normalised convolution with a Gaussian of 0.5 px: the bins are 0.25 px and an arm along the pixel rows samples
   // each star at one sub-pixel phase, so that most bins of a band can be empty; the profile is smooth at that scale
   var ks = 0.5 / h, kh = Math.ceil(3 * ks), kern = [], tabs = [], good = [], diag = [];
   for (i = -kh; i <= kh; i++) kern.push(Math.exp(-0.5 * i * i / (ks * ks)));
   for (b = 0; b < nB; b++) {
      var sm = new Float64Array(nb2), vsm = new Float64Array(nb2), ok = true, q2;
      for (i = 0; i < nb2; i++) {
         var sa = 0, sw = 0, sw2 = 0;
         for (q2 = -kh; q2 <= kh; q2++) {
            var ii = i + q2, kq = kern[q2 + kh];
            if (ii < 0 || ii >= nb2) continue;
            sa += kq * acc[b][ii]; sw += kq * wac[b][ii]; sw2 += kq * kq * wac[b][ii];
         }
         sm[i] = sw > 0 ? sa / sw : NaN; vsm[i] = sw > 0 ? sw2 / (sw * sw) : NaN;      // estimate and its variance
      }
      var tot = 0;
      for (i = 0; i < nb2; i++) { if (!(sm[i] === sm[i])) { ok = false; break; } tot += sm[i] * h; }
      var noise = NaN;
      if (ok && tot > 0) {
         for (i = 0; i < nb2; i++) sm[i] /= tot;
         noise = Math.sqrt(vsm[half]) / tot;
         ok = noise < 0.05 * sm[half];
      } else ok = false;
      diag.push({ tot: tot, noise: noise, peak: sm[half] });
      tabs.push(ok ? US_xTable(sm, h, half) : null);
      good.push(ok);
   }
   for (b = 0; b < nB; b++) if (!tabs[b]) {
      var best = -1;
      for (i = 0; i < nB; i++) if (good[i] && (best < 0 || Math.abs(i - b) < Math.abs(best - b))) best = i;
      tabs[b] = best >= 0 ? tabs[best] : fallback;
   }
   var XB = US_xBands(edges, tabs);
   XB.good = good; XB.diag = diag;
   return XB;
}

// ---------------------------------------------------------------------------
// Subtraction
// ---------------------------------------------------------------------------

// Spike model of one star at (r, s) on arm template P: m = a P(r) X(s; r) g(r), g = 1 - (r / rc)^-q beyond the
// protected core rc (the core is kept, with a smooth edge), 0 inside.
function US_model(P, XB, a, rc, q, r, s) {
   if (r <= rc) return 0;
   return a * US_tplAt(P, r) * US_xEval(XB, r, s) * (1 - Math.pow(r / rc, -q));
}
// Last radius where the arm's model reaches eps noise sd on its axis (-1: nowhere).
function US_armEnd(P, XB, a, F, eps) {
   var x0 = US_xEval(XB, 100, 0);
   for (var r = P.length - 1; r >= 0; r--) if (a * Math.abs(P[r]) * x0 >= eps * F.sig) return r + 1;
   return -1;
}

// Matching kernel of one star's spike model, arm by arm, in radial segments: a 3 x 3 kernel on the model's copies
// shifted by dr in {-2, 0, 2} px along the arm and ds in {-1, 0, 1} px across it, d = sum_t k_t m(r - dr_t, s - ds_t),
// fitted to the pixels within the model's extent minus the bin fits' background (weights 1 / sd^2 of the bin fits; a
// second pass without the pixels beyond 4 sd).  The 9 taps are parameterised by the tensor products of {1, D, D2}
// along and across the arm (identity, first and second differences): amplitude, shift and width across the arm, shift
// and width along it, and four cross terms, each with its own Gaussian prior (o.kernelPrior: sd of [amplitude, shift
// across (px), width across, shift along (px), width along, cross terms]) around the identity.  So the star's own
// local amplitude, position and width where its spike departs from the frame's template, without chasing noise where
// the spike is faint.  Segments of max(16, r / 4) px over the fitted bins up to the arm's end.  item: the star's
// {pix, fit} from the profiles.  Returns per arm an array of {c: segment centre, k: Float64Array(9) taps (index
// (dr / 2 + 1) * 3 + ds + 1), m: modes}.
function US_kernelModes(o) {
   var R = [[0, 1, 0], [-0.25, 0, 0.25], [0.25, -0.5, 0.25]], S = [[0, 1, 0], [-0.5, 0, 0.5], [1, -2, 1]];
   var pr = o.kernelPrior, sd = [pr[0], pr[1], pr[2], pr[3], pr[5], pr[5], pr[4], pr[5], pr[5]];
   var T = [], mu = [], a, b, i, j;
   // mode order: (I,I) (I,Ds) (I,D2s) (Dr,I) (Dr,Ds) (Dr,D2s) (D2r,I) (D2r,Ds) (D2r,D2s)
   for (a = 0; a < 3; a++) for (b = 0; b < 3; b++) {
      var row = new Float64Array(9);
      for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) row[i * 3 + j] = R[a][i] * S[b][j];
      T.push(row); mu.push(a === 0 && b === 0 ? 1 : 0);
   }
   return { T: T, mu: mu, sd: sd };
}
function US_kernelFit(F, st, arms, Ps, XB, a, o, item) {
   var xe = US_xExt(XB) + 1, rc = st.rc, q = o.coreQ, A = F.A, out = [], j, t, u, md = US_kernelModes(o), T = md.T;
   var DR = [-2, -2, -2, 0, 0, 0, 2, 2, 2], DS = [-1, 0, 1, -1, 0, 1, -1, 0, 1];
   var N = new Float64Array(81), rhs = new Float64Array(9), cp = new Float64Array(9);
   for (j = 0; j < arms.length; j++) {
      var P = Ps[j], pix = item.pix[j], bf = item.fit[j], segs = [];
      var rEnd = US_armEnd(P, XB, a, F, o.eps), rLast = Math.min(rEnd, pix.r0 + pix.nb);
      var r0 = pix.r0;
      while (r0 < rLast) {
         var L = Math.max(16, Math.round(r0 / 4)), r1 = Math.min(rLast, r0 + L);
         if (rLast - r1 < L / 2) r1 = rLast;
         // pixels of the segment: the modes' regressors and the data minus the background
         var rows = [], dat = [], wts = [], b, i;
         for (b = r0 - pix.r0; b < r1 - pix.r0; b++) {
            if (!(bf.A[b] === bf.A[b]) || !(bf.sd[b] > 0)) continue;
            var rb = pix.r0 + b + 0.5, w = 1 / (bf.sd[b] * bf.sd[b]);
            for (i = pix.start[b]; i < pix.start[b + 1]; i++) {
               var s = pix.s[i], r = pix.r[i];
               if (s > xe || s < -xe) continue;
               var any = false;
               for (t = 0; t < 9; t++) { cp[t] = US_model(P, XB, a, rc, q, r - DR[t], s - DS[t]); if (cp[t] !== 0) any = true; }
               if (!any) continue;
               var row = new Float64Array(9);
               for (u = 0; u < 9; u++) { var acc = 0; for (t = 0; t < 9; t++) acc += T[u][t] * cp[t]; row[u] = acc; }
               rows.push(row); wts.push(w);
               dat.push(A[pix.idx[i]] - bf.b0[b] - bf.b1[b] * s - bf.b2[b] * (r - rb) - bf.b3[b] * 0.01 * s * s);
            }
         }
         var c = null, use = [], n = rows.length;
         for (i = 0; i < n; i++) use.push(true);
         for (var pass = 0; pass < 2 && n >= 30; pass++) {
            for (t = 0; t < 81; t++) N[t] = 0;
            for (t = 0; t < 9; t++) rhs[t] = 0;
            for (i = 0; i < n; i++) {
               if (!use[i]) continue;
               var rw = rows[i], wi = wts[i];
               for (t = 0; t < 9; t++) { rhs[t] += wi * rw[t] * dat[i]; for (u = 0; u <= t; u++) N[t * 9 + u] += wi * rw[t] * rw[u]; }
            }
            for (t = 0; t < 9; t++) {
               for (u = 0; u < t; u++) N[u * 9 + t] = N[t * 9 + u];
               var ip = 1 / (md.sd[t] * md.sd[t]);
               N[t * 9 + t] += ip; rhs[t] += ip * md.mu[t];
            }
            c = US_solveSPD(N, 9, rhs);
            if (!c) break;
            if (pass === 0) {
               for (i = 0; i < n; i++) { var mv = 0; for (t = 0; t < 9; t++) mv += c[t] * rows[i][t]; use[i] = Math.abs(dat[i] - mv) * Math.sqrt(wts[i]) <= 4; }
            }
         }
         if (c) {
            var k = new Float64Array(9);
            for (u = 0; u < 9; u++) for (t = 0; t < 9; t++) k[t] += c[u] * T[u][t];
            segs.push({ c: 0.5 * (r0 + r1), k: k, m: c });
         }
         r0 = r1;
      }
      out.push(segs);
   }
   return out;
}

// ---------------------------------------------------------------------------
// Wings of the spikes' cross profile
// ---------------------------------------------------------------------------

// The cross profile X is measured against the flanks next to the line (to about 3 fwhm), which also hold the spike's
// broad wings (the seeing halo of the line): there the wings go into the background, X has none, and on the brightest
// stars they are a spike left in the stack.  Measured here on the brightest stars' arms against a background from far
// flanks (wingIn <= |s| / fwhm <= wingOut, linear across and along the arm per radial bin, a second pass without the
// pixels beyond 4 sd): the data minus that background minus the core model a P(r) X(s; r), divided by the line's
// amplitude a P(r), pooled over the stars, arms and radii (weights (a P / sd)^2) in s bins of h px.  Only where the far
// flanks stay within the mid-angle between arms (r >= wingOut fwhm / sFrac).  Made symmetric, smoothed (Gaussian of
// 1 px) and tapered to 0 over the last fwhm before wingIn fwhm.  Used when its integral is positive, at least wingZ
// times its error and at most 0.3 of the core's unit integral (a Moffat line spread function holds about 0.06 to 0.11
// of its flux beyond 1.5 fwhm), and when it is a wing: its mean over the outer third of the window below half its mean
// within 1 fwhm of the axis (the pixels are taken in polar coordinates, so a round halo is flat across the window; a
// level that stays flat out to the window's edge is structure of the background along the ring at that radius, a
// lopsided halo for instance, not light of the spike).  Returns {W: table (US_xTable) or null, tot: integral, z: its significance, n: bins
// used, stars: stars used, outer: that ratio}.
function US_measureWings(F, stars, arms, Ps, XB, o, excl, fw, sFrac) {
   var h = 0.5, sF0 = o.wingIn * fw, sF1 = o.wingOut * fw, half = Math.ceil(sF0 / h), nb2 = 2 * half + 1;
   var acc = new Float64Array(nb2), wac = new Float64Array(nb2), nUsed = 0, k, j, b, i, a, c;
   var cand = [];
   for (k = 0; k < stars.length; k++) if (stars[k].a > 0 && stars[k].snr >= o.minSNR) cand.push(stars[k]);
   cand.sort(function (p, q) { return q.a - p.a; });
   if (cand.length > o.wingStars) cand.length = o.wingStars;
   var N = new Float64Array(9), rhs = new Float64Array(3);
   for (k = 0; k < cand.length; k++) {
      var st = cand[k], ex = function (x, y) { return excl(x, y, st.id); };
      for (j = 0; j < arms.length; j++) {
         var P = (st.Pk || Ps)[j], rEnd = Math.min(st.R, US_armEnd(P, XB, st.a, F, o.eps)), r0 = Math.max(st.rIn, Math.ceil(sF1 / sFrac));
         if (rEnd - r0 < 8) continue;
         var pix = US_armPixels(F, st.cx, st.cy, arms[j].phi, r0, rEnd, sF1, sFrac, ex);
         for (b = 0; b < pix.nb; b++) {
            var k0 = pix.start[b], n = pix.start[b + 1] - k0, rb = pix.r0 + b + 0.5, pv = st.a * US_tplAt(P, rb);
            if (!(pv > 0) || n < 20) continue;
            var use = [], nl = 0, nr = 0, sol = null, sd = 0;
            for (i = 0; i < n; i++) {
               var si = pix.s[k0 + i], far = si <= -sF0 || si >= sF0;
               use.push(far);
               if (far) { if (si < 0) nl++; else nr++; }
            }
            if (nl < 5 || nr < 5) continue;
            for (var pass = 0; pass < 2; pass++) {
               for (a = 0; a < 9; a++) N[a] = 0;
               for (a = 0; a < 3; a++) rhs[a] = 0;
               var nu = 0;
               for (i = 0; i < n; i++) {
                  if (!use[i]) continue;
                  var f1 = pix.s[k0 + i], f2 = pix.r[k0 + i] - rb, v1 = F.A[pix.idx[k0 + i]], fv = [1, f1, f2];
                  for (a = 0; a < 3; a++) { rhs[a] += fv[a] * v1; for (c = 0; c < 3; c++) N[a * 3 + c] += fv[a] * fv[c]; }
                  nu++;
               }
               if (nu < 10) { sol = null; break; }
               sol = US_solveSPD(N, 3, rhs);
               if (!sol) break;
               var res = [];
               for (i = 0; i < n; i++) {
                  if (!use[i]) continue;
                  res.push(Math.abs(F.A[pix.idx[k0 + i]] - sol[0] - sol[1] * pix.s[k0 + i] - sol[2] * (pix.r[k0 + i] - rb)));
               }
               sd = Math.max(1.4826 * US_medianCopy(res, res.length), 0.5 * F.sig);
               if (pass === 0) for (i = 0; i < n; i++) {
                  if (!use[i]) continue;
                  var rs = F.A[pix.idx[k0 + i]] - sol[0] - sol[1] * pix.s[k0 + i] - sol[2] * (pix.r[k0 + i] - rb);
                  if (Math.abs(rs) > 4 * sd) use[i] = false;
               }
            }
            if (!sol) continue;
            var w = pv * pv / (sd * sd);
            for (i = 0; i < n; i++) {
               var s2 = pix.s[k0 + i];
               if (s2 <= -sF0 || s2 >= sF0) continue;
               var r2 = pix.r[k0 + i], e = F.A[pix.idx[k0 + i]] - sol[0] - sol[1] * s2 - sol[2] * (r2 - rb) - US_model(P, XB, st.a, st.rc, o.coreQ, r2, s2);
               if (Math.abs(e) > 6 * sd) continue;          // a field star or a crossing spike in the window
               var q = Math.round(s2 / h) + half;
               acc[q] += w * e / pv; wac[q] += w;
            }
            nUsed++;
         }
      }
   }
   var tot = 0, vt = 0;
   for (i = 0; i < nb2; i++) if (wac[i] > 0) { tot += acc[i] / wac[i] * h; vt += h * h / wac[i]; }
   var z = vt > 0 ? tot / Math.sqrt(vt) : 0, out = { W: null, tot: tot, z: z, n: nUsed, stars: cand.length, outer: NaN };
   var si0 = 0, wi0 = 0, so0 = 0, wo0 = 0;
   for (i = 0; i < nb2; i++) {
      var sa0 = Math.abs(i - half) * h;
      if (sa0 <= fw) { si0 += acc[i]; wi0 += wac[i]; } else if (sa0 >= 2 * sF0 / 3) { so0 += acc[i]; wo0 += wac[i]; }
   }
   out.outer = wi0 > 0 && wo0 > 0 && si0 > 0 ? (so0 / wo0) / (si0 / wi0) : NaN;
   if (!(z >= o.wingZ) || !(tot <= 0.3) || !(out.outer < 0.5)) return out;
   // symmetric, smoothed (normalised convolution, Gaussian of 1 px), tapered
   var sym = new Float64Array(nb2), wsym = new Float64Array(nb2), v = new Float64Array(nb2), ks = 1 / h, kh = Math.ceil(3 * ks);
   for (i = 0; i < nb2; i++) { var i2 = 2 * half - i; sym[i] = acc[i] + acc[i2]; wsym[i] = wac[i] + wac[i2]; }
   for (i = 0; i < nb2; i++) {
      var sa = 0, sw = 0;
      for (var t = -kh; t <= kh; t++) {
         var ii = i + t;
         if (ii < 0 || ii >= nb2) continue;
         var kt = Math.exp(-0.5 * t * t / (ks * ks));
         sa += kt * sym[ii]; sw += kt * wsym[ii];
      }
      var sv = Math.abs(i - half) * h;
      v[i] = sw > 0 ? sa / sw : 0;
      if (sv > sF0 - fw) v[i] *= 0.5 * (1 + Math.cos(Math.PI * Math.min(1, (sv - (sF0 - fw)) / fw)));
   }
   var W = US_xTable(v, h, half);
   W.ext = sF0;
   out.W = W;
   return out;
}
// The wings' part of the model: a P(r) W(s) g(r).
function US_wingModel(P, W, a, rc, q, r, s) {
   if (r <= rc) return 0;
   return a * US_tplAt(P, r) * US_xAt(W, s) * (1 - Math.pow(r / rc, -q));
}

// Spike model of one star (amplitude a) subtracted from F.A (and added to removed when given): for each arm the
// pixels with |s| <= the cross profile's extent (and its wings', XB.W) and rc <= r <= the arm's end (US_armEnd).  With
// K (US_kernelFit) the core model there is the kernel's sum of shifted copies, the taps interpolated linearly between
// segment centres and held beyond them; the wings are added as they are.  Pixels without data or at or above F.satCut
// are untouched.  Returns the number of pixels changed.
function US_subtractStar(F, st, arms, Ps, XB, a, o, removed, K) {
   var xe = Math.max(US_xExt(XB), XB.W ? XB.W.ext : 0), nchg = 0, j, Wt = XB.W || null;
   var DR = [-2, -2, -2, 0, 0, 0, 2, 2, 2], DS = [-1, 0, 1, -1, 0, 1, -1, 0, 1], kk = new Float64Array(9);
   for (j = 0; j < arms.length; j++) {
      var P = Ps[j], rEnd = US_armEnd(P, XB, a, F, o.eps);
      if (rEnd <= st.rc) continue;
      var segs = K ? K[j] : null;
      if (segs && !segs.length) segs = null;
      var ux = Math.cos(arms[j].phi), uy = Math.sin(arms[j].phi), rc = st.rc, q = o.coreQ, A = F.A, sat = F.satCut;
      var rhoMin = rc > xe ? Math.sqrt(rc * rc - xe * xe) : 0.5;
      US_bandScan(st.cx, st.cy, ux, uy, rhoMin, rEnd + 2, xe + 1, F.W, F.H, function (i, x, y, rho, t) {
         if (rho <= 0) return;
         var rr = Math.sqrt(rho * rho + t * t);
         if (rr < rc || rr > rEnd + 2) return;
         var s = rr * Math.atan2(t, rho);
         if (s > xe + 1 || s < -xe - 1) return;
         var v = A[i];
         if (!(v > US_MIN_PIX) || v >= sat) return;
         var m = 0, tt;
         if (!segs) {
            if (rr > rEnd || s > xe || s < -xe) return;
            m = US_model(P, XB, a, rc, q, rr, s) + (Wt ? US_wingModel(P, Wt, a, rc, q, rr, s) : 0);
         } else {
            var ns = segs.length, g = 0;
            if (rr <= segs[0].c) for (tt = 0; tt < 9; tt++) kk[tt] = segs[0].k[tt];
            else if (rr >= segs[ns - 1].c) for (tt = 0; tt < 9; tt++) kk[tt] = segs[ns - 1].k[tt];
            else {
               while (g < ns - 2 && rr > segs[g + 1].c) g++;
               var f = (rr - segs[g].c) / (segs[g + 1].c - segs[g].c);
               for (tt = 0; tt < 9; tt++) kk[tt] = segs[g].k[tt] + f * (segs[g + 1].k[tt] - segs[g].k[tt]);
            }
            for (tt = 0; tt < 9; tt++) if (kk[tt] !== 0) m += kk[tt] * US_model(P, XB, a, rc, q, rr - DR[tt], s - DS[tt]);
            if (Wt && rr <= rEnd) m += US_wingModel(P, Wt, a, rc, q, rr, s);
         }
         if (m === 0) return;
         A[i] = v - m;
         if (removed) removed[i] += m;
         nchg++;
      });
   }
   return nchg;
}

// Extra pass on one bright star, after the subtraction: what is left along its arms.  The model shares its cross profile
// and its wings with the other stars; the brightest stars' own ones differ a little, and what little is left (a few % of
// the spike's height, a band some 3 fwhm wide) is far above the noise around them.  It is measured as it is, with
// no model: at each radius the pixels minus a straight baseline through the two flanks (o.wingIn to o.wingOut fwhm from
// the axis), then, at each distance s from the axis (1 px steps), the median along the arm over +-max(6, r / 12) px:
// only what runs along the arm stays, field stars and structures crossing it do not.  Smoothed across (Gaussian of 1 px),
// shrunk where it does not stand out of its noise (1 - 2 / z^2), faded out towards the flanks, and held within
// +-o.strongCap x the height of the spike removed there (its mean over the same radii): where there was hardly any spike
// hardly anything changes.  A negative rest (too much removed) is given back in the same way.
// Returns the number of pixels changed.
function US_extraPass(F, st, arms, Ps, XB, o, excl, fw, sFrac, removed) {
   var s0 = o.wingIn * fw, s1 = o.wingOut * fw, half = Math.ceil(s0), ns = 2 * half + 1, nchg = 0, j, b, i, a, c, q, t;
   var ex = function (x, y) { return excl(x, y, st.id, true); };
   for (j = 0; j < arms.length; j++) {
      var P = Ps[j], rEnd = Math.min(st.R, US_armEnd(P, XB, st.a, F, o.eps)), r0 = Math.max(st.rIn, Math.ceil(s1 / sFrac));
      if (rEnd - r0 < 24) continue;
      var pix = US_armPixels(F, st.cx, st.cy, arms[j].phi, r0, rEnd, s1, sFrac, ex), nb = pix.nb;
      // residual by radius and distance across
      var G = new Float32Array(nb * ns), sdb = new Float64Array(nb);
      for (i = 0; i < G.length; i++) G[i] = NaN;
      for (b = 0; b < nb; b++) {
         var k0 = pix.start[b], n = pix.start[b + 1] - k0, rb = pix.r0 + b + 0.5, use = [], nl = 0, nr = 0, sol = null, sd = 0;
         for (i = 0; i < n; i++) {
            var si = pix.s[k0 + i], far = si <= -s0 || si >= s0;
            use.push(far);
            if (far) { if (si < 0) nl++; else nr++; }
         }
         if (nl < 5 || nr < 5) continue;
         for (var pass = 0; pass < 2; pass++) {
            var N = new Float64Array(9), rhs = new Float64Array(3), nu = 0, res = [];
            for (i = 0; i < n; i++) {
               if (!use[i]) continue;
               var fv = [1, pix.s[k0 + i], pix.r[k0 + i] - rb], v1 = F.A[pix.idx[k0 + i]];
               for (a = 0; a < 3; a++) { rhs[a] += fv[a] * v1; for (c = 0; c < 3; c++) N[a * 3 + c] += fv[a] * fv[c]; }
               nu++;
            }
            sol = nu >= 10 ? US_solveSPD(N, 3, rhs) : null;
            if (!sol) break;
            for (i = 0; i < n; i++) if (use[i]) res.push(Math.abs(F.A[pix.idx[k0 + i]] - sol[0] - sol[1] * pix.s[k0 + i] - sol[2] * (pix.r[k0 + i] - rb)));
            sd = Math.max(1.4826 * US_medianCopy(res, res.length), 0.5 * F.sig);
            if (pass === 0) for (i = 0; i < n; i++)
               if (use[i] && Math.abs(F.A[pix.idx[k0 + i]] - sol[0] - sol[1] * pix.s[k0 + i] - sol[2] * (pix.r[k0 + i] - rb)) > 3 * sd) use[i] = false;
         }
         if (!sol) continue;
         sdb[b] = sd;
         var sum = new Float64Array(ns), cnt = new Int32Array(ns);
         for (i = 0; i < n; i++) {
            q = Math.round(pix.s[k0 + i]) + half;
            if (q < 0 || q >= ns) continue;
            sum[q] += F.A[pix.idx[k0 + i]] - sol[0] - sol[1] * pix.s[k0 + i] - sol[2] * (pix.r[k0 + i] - rb);
            cnt[q]++;
         }
         for (q = 0; q < ns; q++) if (cnt[q]) G[b * ns + q] = sum[q] / cnt[q];
      }
      // medians along the arm, every 2 px of radius
      var nk = Math.ceil(nb / 2) + 1, C = new Float64Array(nk * ns), buf = new Float64Array(2 * nb + 2), g = [Math.exp(-2), Math.exp(-0.5), 1, Math.exp(-0.5), Math.exp(-2)];
      for (var k = 0; k < nk; k++) {
         var bc = Math.min(nb - 1, 2 * k), rc = r0 + bc + 0.5, hw = Math.max(6, Math.round(rc / 12)), b0 = Math.max(0, bc - hw), b1 = Math.min(nb - 1, bc + hw);
         var row = new Float64Array(ns), sdr = new Float64Array(ns), ht = 0, nh = 0;
         for (b = b0; b <= b1; b++) { ht += st.a * US_tplAt(P, r0 + b + 0.5) * US_xEval(XB, r0 + b + 0.5, 0); nh++; }
         var cap = o.strongCap * Math.max(0, ht / nh);
         for (q = 0; q < ns; q++) {
            // at least 0.6 of the window's radii: a wider window where field stars hide some
            var m = 0, need = Math.ceil(0.6 * (2 * hw + 1)), w0 = bc, w1 = bc + 1;
            while (m < need && (w0 >= 0 || w1 < nb) && w1 - w0 < 6 * hw) {
               if (w0 >= 0) { var gv = G[w0 * ns + q]; if (gv === gv) buf[m++] = gv; w0--; }
               if (w1 < nb) { var gw = G[w1 * ns + q]; if (gw === gw) buf[m++] = gw; w1++; }
            }
            for (b = b0; b <= b1; b++) if (b <= w0 || b >= w1) { var gx = G[b * ns + q]; if (gx === gx) buf[m++] = gx; }
            if (m < 7) { row[q] = NaN; continue; }
            row[q] = US_medianCopy(buf, m);
            sdr[q] = 1.25 * Math.max(US_madSigma(buf, m, row[q]), 0.3 * F.sig) / Math.sqrt(m);
         }
         for (q = 0; q < ns; q++) {
            var sa = 0, sw = 0, sv = 0;
            for (t = -2; t <= 2; t++) if (q + t >= 0 && q + t < ns && row[q + t] === row[q + t]) { sa += g[t + 2] * row[q + t]; sw += g[t + 2]; sv += g[t + 2] * g[t + 2] * sdr[q + t] * sdr[q + t]; }
            if (!(sw > 0)) continue;
            var val = sa / sw, z2 = val * val * sw * sw / Math.max(sv, 1e-300), as = Math.abs(q - half);
            val *= Math.max(0, 1 - 2 / Math.max(z2, 1e-9));
            if (as > s0 - fw) val *= 0.5 * (1 + Math.cos(Math.PI * Math.min(1, (as - (s0 - fw)) / fw)));
            C[k * ns + q] = US_clip(val, -cap, cap);
         }
      }
      // evened out along the arm (mean of 7 rows, 14 px) so that no step is left
      var C2 = new Float64Array(nk * ns);
      for (q = 0; q < ns; q++) for (k = 0; k < nk; k++) {
         var se = 0, ne = 0;
         for (t = Math.max(0, k - 3); t <= Math.min(nk - 1, k + 3); t++) { se += C[t * ns + q]; ne++; }
         C2[k * ns + q] = se / ne;
      }
      C = C2;
      // subtraction, faded in over the first 12 px and out over the last 24 px of the arm
      var pa = US_armPixels(F, st.cx, st.cy, arms[j].phi, r0, rEnd, Math.min(s0, s1), sFrac, null);
      for (i = 0; i < pa.idx.length; i++) {
         var uk = (pa.r[i] - r0 - 0.5) / 2, us = pa.s[i] + half, ik = Math.floor(uk), is = Math.floor(us);
         if (ik < 0) { ik = 0; uk = 0; }
         if (ik >= nk - 1 || is < 0 || is >= ns - 1) continue;
         var fk = uk - ik, fs = us - is, o0 = ik * ns + is;
         var d = (1 - fk) * ((1 - fs) * C[o0] + fs * C[o0 + 1]) + fk * ((1 - fs) * C[o0 + ns] + fs * C[o0 + ns + 1]);
         d *= Math.min(1, (pa.r[i] - r0) / 12) * Math.min(1, (rEnd - pa.r[i]) / 24);
         if (d === 0) continue;
         F.A[pa.idx[i]] -= d;
         if (removed) removed[pa.idx[i]] += d;
         nchg++;
      }
   }
   return nchg;
}

// ---------------------------------------------------------------------------
// Amplitudes of the unsaturated stars
// ---------------------------------------------------------------------------

// Diffraction is linear: the spikes of an unsaturated star are its flux times one constant kappa of the frame.  kappa is
// fitted on the own amplitudes of all the unsaturated stars, faint ones included (a cut on their signal-to-noise would
// keep their upward fluctuations): weighted least squares a = kappa x flux, Huber weights at 2 sd, the fits' scatter
// beyond their formal errors (infl, a variance factor >= 1) from the median squared residual.  Each unsaturated star then
// takes the posterior mean of its own fit (variance infl / den) and kappa x flux (prior sd tau x kappa x flux, plus
// kappa's own error): the faint stars, whose own fits are mostly noise, get about kappa x flux and the brighter ones
// about their own fits.  The saturated stars keep their own fits (their aperture flux is only a lower bound).
// stars: {a, den (1 / variance of a), flux, sat}; sets aFit, aPrior, a and prior on the unsaturated ones.
// Returns {kappa, err, infl, n, used} (used: kappa above 5 times its error, the prior applied) or null (< 3 stars).
function US_fluxPrior(stars, tau) {
   var use = [], k, it;
   for (k = 0; k < stars.length; k++) {
      var s = stars[k];
      if (!s.sat && s.den > 0 && s.flux > 0 && s.a === s.a) use.push(s);
   }
   if (use.length < 3) return null;
   var n = use.length, w = new Float64Array(n), r2 = new Float64Array(n), kap = 0, infl = 1, info = 0;
   for (k = 0; k < n; k++) w[k] = use[k].den;
   for (it = 0; it < 10; it++) {
      var num = 0;
      info = 0;
      for (k = 0; k < n; k++) { num += w[k] * use[k].a * use[k].flux; info += w[k] * use[k].flux * use[k].flux; }
      kap = num / info;
      for (k = 0; k < n; k++) { var r = use[k].a - kap * use[k].flux; r2[k] = r * r * use[k].den; }
      infl = Math.max(1, US_medianCopy(r2, n) / 0.455);
      for (k = 0; k < n; k++) { var z = Math.sqrt(r2[k] / infl); w[k] = use[k].den * (z <= 2 ? 1 : 2 / z); }
   }
   var err = Math.sqrt(infl / info), used = kap > 5 * err;
   if (used) for (k = 0; k < n; k++) {
      var st = use[k], ap = kap * st.flux, vp = tau * tau * ap * ap + err * err * st.flux * st.flux, d = st.den / infl;
      st.aFit = st.a; st.aPrior = ap;
      st.a = (st.a * d + ap / vp) / (d + 1 / vp);
      st.prior = true;
   }
   return { kappa: kap, err: err, infl: infl, n: n, used: used };
}

// ---------------------------------------------------------------------------
// Each star's own departure from the templates
// ---------------------------------------------------------------------------

// The templates are shared by the stars of the frame and the brightest star weighs most in them, but the spikes of the
// others need not follow them exactly: in broadband frames the ratios between the arms change across the field, and
// the spikes of the fainter saturated stars fall off faster with radius than the brightest one's (subtracted with the
// shared templates they leave a dark line beyond about 100 px).  So each star gets a smooth correction of the
// templates, c_j(r) = exp(d_j + g (ln r - u0)) held within [exp(-1.5), exp(0.5)] at every radius (lowering the model
// is safer than raising it, see below): a level per arm (d_j, prior sd o.shapeArm) and a radial power-law tilt
// common to its arms (g, prior sd o.shapeSlope), fitted by Gauss-Newton on its own line fluxes A_j(r) (weights
// 1 / sA^2, Huber weights at 3 sd) and shrunk towards 1 by the priors: a faint star keeps the templates, a bright one
// follows its own spikes.  u0 is the information-weighted mean of ln r and the levels are centred on their
// information-weighted mean, so the star's amplitude (its own fit or the flux prior's) is kept.  The tilt is held at
// the ends of the radii the star was measured on (no extrapolation).  In a crowded field a neighbour's parallel arm
// runs inside the star's own measurement strip and would pass for its spike: the radial bins where a neighbour's
// predicted spike (nbs, US_parallelNeighbours, with the shared templates) exceeds 0.1 of the star's own model plus the
// bin's noise sd, or where the neighbour's core lies, are left out of this fit.  Only the stars whose amplitude
// reaches o.shapeSNR get a correction, and only the bins where the star's own model reaches 0.1 of the bin's noise sd
// are fitted: further out a faint star's arm holds whatever else lies along it (nebulosity, a companion's spike), which
// a tilt would then subtract.  item: {r0, nb, arms: [{A, sA}]}; st: the star ({a, snr}); Ps: the templates (nR radii);
// stars: all the stars ({a, rc}).  Returns {Pk: per-arm templates times c_j, d: Float64Array, g, zg: g in its
// posterior sd, n: bins used, nOut: bins left out for neighbours} or null (no correction).
function US_starShape(item, st, Ps, nR, o, nbs, stars) {
   var a = st.a;
   if (!item || !(a > 0) || !(st.snr >= o.shapeSNR)) return null;
   var nA = Ps.length, np = nA + 1, j, b, it, nOut = 0;
   var td = o.shapeArm > 0 ? o.shapeArm : 1e-4, tg = o.shapeSlope > 0 ? o.shapeSlope : 1e-4;
   var J = [], U = [], M = [], Y = [], S = [], su = 0, sw = 0, uMin = Infinity, uMax = -Infinity;
   for (j = 0; j < nA; j++) {
      var Aj = item.arms[j].A, sj = item.arms[j].sA, Pj = Ps[j], nbj = nbs ? nbs[j] : [];
      for (b = 0; b < item.nb; b++) {
         var r = item.r0 + b;
         if (r >= nR || r < 1 || !(Aj[b] === Aj[b]) || !(sj[b] > 0)) continue;
         var m = a * Pj[r];
         if (!(m > 0) || m < 0.1 * sj[b]) continue;
         var cont = 0;
         for (var q = 0; q < nbj.length; q++) {
            var sm = stars[nbj[q].m], dr = r + 0.5 - nbj[q].l, ad = Math.abs(dr);
            if (!(sm.a > 0)) continue;
            if (ad < 2 * sm.rc + 10) { cont = Infinity; break; }
            cont += sm.a * US_tplAt(Ps[dr > 0 ? j : (j + (nA >> 1)) % nA], ad);
         }
         if (cont > 0.1 * m + sj[b]) { nOut++; continue; }
         var u = Math.log(r + 0.5), w = m * m / (sj[b] * sj[b]);
         J.push(j); U.push(u); M.push(m); Y.push(Aj[b]); S.push(sj[b]);
         su += w * u; sw += w;
         if (u < uMin) uMin = u;
         if (u > uMax) uMax = u;
      }
   }
   var n = J.length;
   if (n < 8 || !(sw > 0)) return null;
   var u0 = su / sw, x = new Float64Array(np), N = new Float64Array(np * np), rhs = new Float64Array(np), h = new Float64Array(n);
   var info = new Float64Array(nA);
   for (b = 0; b < n; b++) h[b] = 1;
   for (it = 0; it < 8; it++) {
      for (b = 0; b < np * np; b++) N[b] = 0;
      for (b = 0; b < np; b++) rhs[b] = 0;
      for (j = 0; j < nA; j++) info[j] = 0;
      for (b = 0; b < n; b++) {
         var du = U[b] - u0, mc = M[b] * Math.exp(x[J[b]] + x[nA] * du), res = Y[b] - mc, w2 = h[b] / (S[b] * S[b]), jj = J[b];
         N[jj * np + jj] += w2 * mc * mc;
         N[jj * np + nA] += w2 * mc * mc * du;
         N[nA * np + jj] += w2 * mc * mc * du;
         N[nA * np + nA] += w2 * mc * mc * du * du;
         rhs[jj] += w2 * mc * res;
         rhs[nA] += w2 * mc * du * res;
         info[jj] += w2 * mc * mc;
      }
      for (j = 0; j < nA; j++) { N[j * np + j] += 1 / (td * td); rhs[j] -= x[j] / (td * td); }
      N[nA * np + nA] += 1 / (tg * tg); rhs[nA] -= x[nA] / (tg * tg);
      var dx = US_solveSPD(N, np, rhs);
      if (!dx) return null;
      var step = 0;
      for (j = 0; j < np; j++) { x[j] = Math.max(-1.5, Math.min(1.5, x[j] + dx[j])); step = Math.max(step, Math.abs(dx[j])); }
      for (b = 0; b < n; b++) {
         var z = Math.abs(Y[b] - M[b] * Math.exp(x[J[b]] + x[nA] * (U[b] - u0))) / S[b];
         h[b] = z <= 3 ? 1 : 3 / z;
      }
      if (step < 1e-4 && it >= 2) break;
   }
   // levels centred on their information-weighted mean: the star's amplitude is kept
   var si = 0, sd0 = 0;
   for (j = 0; j < nA; j++) { si += info[j]; sd0 += info[j] * x[j]; }
   if (si > 0) for (j = 0; j < nA; j++) x[j] -= sd0 / si;
   var L = US_cholesky(N, np), vg = NaN;
   if (L) {
      var e = new Float64Array(np);
      e[nA] = 1;
      vg = US_cholSolve(L, np, e)[nA];
   }
   // the correction at each radius may lower the model to exp(-1.5) but raise it to exp(0.5) at most: the fits that
   // reach these limits come from tight groups of stars whose arms overlap, where a raised model would carve a dark
   // line and a lowered one at worst leaves some spike
   var Pk = [];
   for (j = 0; j < nA; j++) {
      var Pc = new Float64Array(Ps[j].length);
      for (var rr = 0; rr < Pc.length; rr++) {
         if (!(Ps[j][rr] !== 0)) continue;
         var uu = Math.min(uMax, Math.max(uMin, Math.log(rr + 0.5)));
         Pc[rr] = Ps[j][rr] * Math.exp(Math.max(-1.5, Math.min(0.5, x[j] + x[nA] * (uu - u0))));
      }
      Pk.push(Pc);
   }
   var d = new Float64Array(nA);
   for (j = 0; j < nA; j++) d[j] = x[j];
   return { Pk: Pk, d: d, g: x[nA], zg: vg > 0 ? x[nA] / Math.sqrt(vg) : 0, n: n, nOut: nOut };
}

// Amplitude of one star on given templates: weighted least squares over its radial bins, Huber weights at 3 sd.
// Returns {a, den (1 / variance of a), snr}.
function US_ampFit(item, Ps, nR, a0) {
   var a = a0, den = 0, it, j, b;
   for (it = 0; it < 15; it++) {
      var nn = 0, dd = 0;
      den = 0;
      for (j = 0; j < Ps.length; j++) {
         var Aj = item.arms[j].A, sj = item.arms[j].sA, P = Ps[j];
         for (b = 0; b < item.nb; b++) {
            var r = item.r0 + b;
            if (r >= nR || !(Aj[b] === Aj[b]) || !(sj[b] > 0)) continue;
            var z = Math.abs(Aj[b] - a * P[r]) / sj[b], i2 = 1 / (sj[b] * sj[b]), w = (z <= 3 ? 1 : 3 / z) * i2;
            nn += w * P[r] * Aj[b]; dd += w * P[r] * P[r]; den += i2 * P[r] * P[r];
         }
      }
      if (!(dd > 0)) return { a: 0, den: 0, snr: 0 };
      var an = nn / dd, done = Math.abs(an - a) <= 1e-4 * Math.abs(an);
      a = an;
      if (done) break;
   }
   return { a: a, den: den, snr: a * Math.sqrt(den) };
}

// For each star and arm, the other stars whose position lies within lat px of the arm's line (either side of the
// star): their parallel arms run along it.  Returns per star, per arm, [{m: star index, l: offset along the arm, t: offset across}].
function US_parallelNeighbours(stars, arms, lat) {
   var out = [], k, m, j, U = [];
   for (j = 0; j < arms.length; j++) U.push([Math.cos(arms[j].phi), Math.sin(arms[j].phi)]);
   for (k = 0; k < stars.length; k++) {
      var per = [];
      for (j = 0; j < arms.length; j++) per.push([]);
      for (m = 0; m < stars.length; m++) {
         if (m === k) continue;
         var dx = stars[m].cx - stars[k].cx, dy = stars[m].cy - stars[k].cy;
         for (j = 0; j < arms.length; j++) {
            var l = dx * U[j][0] + dy * U[j][1], t = Math.abs(dy * U[j][0] - dx * U[j][1]);
            if (t < lat) per[j].push({ m: m, l: l, t: t });
         }
      }
      out.push(per);
   }
   return out;
}

// ---------------------------------------------------------------------------
// The whole processing of one frame
// ---------------------------------------------------------------------------

function US_defaults() {
   return {
      arms: 0,             // number of spike arms; 0 = found in each frame (4 or 6)
      satFrac: 0.85,       // pixels at or above this fraction of the frame maximum (when it has a flat top): untouched
      brightSigma: 100,    // stars whose 3x3 excess reaches this many noise sd are measured
      maxStars: 60,        // at most this many stars measured and subtracted (the brightest)
      patternStars: 8,     // stars whose ring excess finds the spike pattern
      patternZ: 8,         // the pattern's fold must stand this many sd above its noise
      geoStars: 12,        // stars whose spikes fix the arm angles (and their own centres)
      geoRounds: 5,
      rMax: 0,             // longest arm measured (px); 0 = min(1000, 0.45 x the frame's smaller side)
      maskSigma: 10,       // field stars with an excess of at least this many sd are left out of the fits
      eps: 0.02,           // arms are subtracted down to this fraction of the noise sd (per pixel, on the arm's axis)
      tailZ: 2,            // the templates continue outwards while their local level reaches this many sd (they start at 4)
      coreQ: 10,           // core edge: removal 1 - (r / rc)^-q beyond the protected core rc
      minSNR: 3,           // a star is subtracted when its amplitude reaches this signal-to-noise ratio
      fluxPrior: 0.3,      // unsaturated stars: prior kappa x flux on their amplitudes, this relative sd (0 = off)
      shapeArm: 0.3,       // each star's own correction of the templates: prior sd of its level per arm (log; 0 = off)
      shapeSlope: 0.5,     // and of its radial tilt (power of r; 0 = off)
      shapeSNR: 10,        // only for the stars whose amplitude reaches this signal-to-noise ratio
      wings: true,         // the spikes' broad wings, measured on the brightest stars, subtracted too
      wingIn: 3,           // wings measured within this many fwhm of the arm's axis,
      wingOut: 4.5,        // against a background from the flanks out to this many fwhm
      wingStars: 6,        // on at most this many of the brightest stars
      wingZ: 5,            // used when their integral reaches this many sd
      strong: false,       // extra pass on the brightest stars: what is left along their arms, measured and removed
      strongStars: 5,      // on at most this many stars, those whose amplitude reaches strongSNR
      strongSNR: 50,
      strongCap: 0.35,     // the extra pass removes at most this fraction of the spike's height at each radius
      fwhm: 0,             // seeing FWHM (px); 0 = measured
      kernel: true,        // adaptive subtraction: a matching kernel per star, arm and radial segment
      kernelPrior: [0.15, 0.5, 0.5, 2, 2, 0.2]   // kernel prior sd: amplitude, shift across (px), width across,
                                                 // shift along (px), width along, cross terms
   };
}

// Measures the spike pattern and templates of the frame A (W x H, in place) and subtracts the spikes.
// log(text) receives progress lines; removed (Float32Array W x H, optional) receives the subtracted model.
// Returns a report {n, arms, stars, templates, cross, times, ...}; rep.n = 0: no spike pattern, frame untouched.
function US_unspike(A, W, H, P, log, removed) {
   var t0 = Date.now(), times = {}, i, j, k;
   log = log || function () {};
   function lap(name) { times[name] = (Date.now() - t0) / 1000; }
   var F = US_frameStats(A, W, H);
   F.A = A; F.W = W; F.H = H;
   var S = US_findStars(F, P);
   F.satCut = S.satCut; F.fw = S.fw;
   lap("stars");
   var rep = { version: US_VERSION_CORE, W: W, H: H, sky: F.sky, sig: F.sig, max: F.max, fw: S.fw, be: S.be, nSee: S.nSee,
               nMaxima: S.all.length, nBright: S.bright.length, satCut: S.satCut, n: 0, times: times };
   log("sky " + F.sky.toPrecision(5) + ", noise " + F.sig.toPrecision(4) + ", maximum " + F.max.toPrecision(5) +
       "; seeing FWHM " + S.fw.toFixed(2) + " px, beta " + S.be.toFixed(2) + " (" + S.nSee + " stars); " + S.all.length +
       " stars, " + S.bright.length + " bright, " + S.nFlat + " with a flat top" + (S.satLevel < Infinity ? " (level " + S.satLevel.toPrecision(4) + ")" : ""));
   var stars = S.bright, fw = S.fw;
   if (!stars.length) { log("no bright star: frame untouched"); return rep; }
   // spike pattern
   // (the stars weighted by their brightness relative to the brightest: the spikes of the fainter ones are weaker,
   // and an equal weight only adds their noise)
   var nA = 3600, prof = new Float64Array(nA), nUsed = 0, w2 = 0;
   for (k = 0; k < Math.min(P.patternStars, stars.length); k++) {
      var s0 = stars[k], r0 = Math.max(s0.rc + fw, 10), p = US_ringExcess(A, W, H, s0.cx, s0.cy, r0, r0 + 200, Math.max(1, fw / 3), nA, Math.max(2 * fw, 6));
      if (!p) continue;
      var wk = Math.min(1, Math.max(s0.flux, 0) / Math.max(stars[0].flux, 1e-30)), pm = US_medianCopy(p, nA), psd = US_madSigma(p, nA, pm);
      if (!(psd > 0)) continue;
      wk /= psd;                 // each profile in units of its own noise (nebula adds structure to some)
      for (i = 0; i < nA; i++) prof[i] += wk * p[i];
      wk *= psd;
      w2 += wk * wk; nUsed++;
   }
   if (w2 > 0) for (i = 0; i < nA; i++) prof[i] /= Math.sqrt(w2);
   var pat = US_spikePattern(prof, nA, P.arms ? [P.arms] : [4, 6], P.patternZ);
   rep.pattern = { n: pat.n, z: pat.z, scores: pat.scores, armZ: pat.armZ, stars: nUsed, profile: Array.prototype.slice.call(prof) };
   lap("pattern");
   if (!pat.n) {
      log("no spike pattern (fold scores " + JSON.stringify(pat.scores) + ", need " + P.patternZ + "): frame untouched");
      return rep;
   }
   var arms = [];
   for (j = 0; j < pat.n; j++) arms.push({ phi: pat.arms[j] * Math.PI / 180 });
   log(pat.n + " spike arms (fold score " + pat.z.toFixed(1) + "): " + pat.arms.map(function (d) { return d.toFixed(2); }).join(", ") + " deg");
   // geometry
   // sCore: half width of the line (beyond it the flanks); near the core the flanks reach the mid-angle between arms
   // (sFrac r) and the halo model gives the background's curvature there
   var sCore = US_num(P._sCoreF, 1.5) * fw, smax = sCore + Math.max(8, 1.5 * fw), sFrac = US_num(P._sFracF, 0.5) * 2 * Math.PI / pat.n;
   var rInMin = Math.ceil((sCore + 3) / sFrac);
   var rCap = P.rMax > 0 ? P.rMax : Math.round(Math.min(1000, 0.45 * Math.min(W, H)));
   var g = { sCore: sCore, smax: smax, sFrac: sFrac, quad: P._quad === undefined ? 2 : P._quad };
   // starting cross profile: a Gaussian as wide as the line spread function of the seeing's Moffat profile (power
   // beta - 1/2), wider than the stars' FWHM
   var lsf = P._lsf === false ? fw : (S.be > 1 ? 2 * S.alpha * Math.sqrt(Math.pow(2, 1 / (S.be - 0.5)) - 1) : 1.1 * fw);
   var X0 = US_xGauss(lsf / 2.3548, 0.25, Math.ceil(2.5 * fw / 0.25)), XB = US_xBands([0, Infinity], [X0]);
   var fRef = stars[Math.min(4, stars.length - 1)].flux;
   for (k = 0; k < stars.length; k++) {
      var st = stars[k];
      st.rIn = Math.max(Math.ceil(st.rc), rInMin);
      st.R = k < 10 || st.sat ? rCap : Math.round(Math.min(rCap, Math.max(st.rIn + 24, rCap * Math.sqrt(Math.max(st.flux, 0) / fRef))));
      st.rGeo = Math.min(st.R, 400);
   }
   var geoSet = stars.slice(0, Math.min(P.geoStars, stars.length));
   rep.geometry = US_geometry(F, geoSet, arms, XB, { rounds: P.geoRounds, smax: smax, sFrac: sFrac, sCore: sCore, quad: g.quad, zSeg: 5, eFloor: US_num(P._eFloor, 0.15), excl: null }, log);
   lap("geometry");
   // field stars
   var excl = US_exclusion(F, S, stars, arms, P.maskSigma);
   log("field stars left out of the fits: " + excl.nDisc + " discs (" + excl.nBead + " maxima on spike arms kept)");
   // arm profiles, templates, cross profile, again
   var edges = [0, 6 * fw, 12 * fw, 24 * fw, 48 * fw, Infinity], items = [], tpl = null, Ps = null, sm = null;
   // the brightest stars: the radii left without a fit by the field stars' discs, fitted with the tight discs
   function tighten(st2, sa) {
      for (var j2 = 0; j2 < arms.length; j2++) {
         var A2 = sa.fit[j2].A, nb2 = A2.length, gap = new Uint8Array(nb2), nGap = 0;
         for (var b2 = 0; b2 < nb2; b2++) if (!(A2[b2] === A2[b2])) { gap[b2] = 1; nGap++; }
         if (nGap < 4) continue;
         var pix2 = US_armPixels(F, st2.cx, st2.cy, arms[j2].phi, st2.rIn, st2.R, g.smax, g.sFrac, function (x, y) {
            var dx = x - st2.cx, dy = y - st2.cy, bb = Math.floor(Math.sqrt(dx * dx + dy * dy)) - st2.rIn;
            return excl(x, y, st2.id, bb >= 0 && bb < nb2 && gap[bb] === 1);
         });
         sa.pix[j2] = pix2;
         sa.fit[j2] = US_binFit(F, pix2, XB, false, g.sCore, 4, g.quad);
      }
   }
   function profiles() {
      items = [];
      for (k = 0; k < stars.length; k++) {
         var st2 = stars[k], it = { pix: [], fit: [], r0: st2.rIn, nb: st2.R - st2.rIn, arms: [] };
         if (it.nb < 8) { items.push(null); continue; }
         var sa = US_starArms(F, st2, arms, XB, g, st2.R, false, function (x, y) { return excl(x, y, st2.id); });
         if (k < 10) tighten(st2, sa);
         it.pix = sa.pix; it.fit = sa.fit;
         for (j = 0; j < arms.length; j++) it.arms.push({ A: sa.fit[j].A, sA: sa.fit[j].sA });
         items.push(it);
      }
   }
   function templates() {
      var a0 = [];
      for (k = 0; k < stars.length; k++) a0.push(Math.max(stars[k].flux, 0) / Math.max(stars[0].flux, 1e-30));
      tpl = US_template(items, a0, arms.length, rCap + 1, 25);
      Ps = []; sm = [];
      for (j = 0; j < arms.length; j++) { var br = US_bridge(tpl.P[j], tpl.wP[j]), q = US_smoothTemplate(br.P, br.w, 0.1, 15, P.tailZ); sm.push(q); Ps.push(q.P); }
      for (k = 0; k < stars.length; k++) if (items[k]) items[k].a = tpl.a[k];
   }
   profiles(); templates();
   lap("templates1");
   var tplEnds1 = sm.map(function (q) { return q.end; });
   XB = US_measureCross(F, items, arms, Ps, edges, 0.25, 2.5 * fw, X0);
   if (P._noCross) { XB = US_xBands([0, Infinity], [X0]); XB.good = [false]; XB.diag = []; }
   log("first-pass template ends " + tplEnds1.join(", ") + " px");
   log("cross profile measured in " + XB.good.filter(function (g) { return g; }).length + " of " + (edges.length - 1) + " radial bands (peak / noise " +
       XB.diag.map(function (d) { return d.noise > 0 ? (d.peak / d.noise).toFixed(0) : "-"; }).join(", ") + ")");
   // field stars on the arms: a kept maximum far above the spike's own height there.  The height is the lower of the
   // templates of the arm and of the opposite one (a vane gives both the same), each a median over 13 px of radius: a
   // star on an arm of the brightest star is in that arm's template, not in the opposite one's
   var Pm = Ps.map(function (p) {
      var o = new Float64Array(p.length), v = new Float64Array(13), q1, q2, n1;
      for (q1 = 0; q1 < p.length; q1++) {
         for (n1 = 0, q2 = Math.max(0, q1 - 6); q2 <= Math.min(p.length - 1, q1 + 6); q2++) if (p[q2] > 0) v[n1++] = p[q2];
         o[q1] = n1 ? US_medianCopy(v, n1) : 0;
      }
      return o;
   });
   excl = US_exclusion(F, S, stars, arms, P.maskSigma, function (k2, j2, r2) {
      var h2 = Math.min(US_tplAt(Pm[j2], r2), US_tplAt(Pm[(j2 + (arms.length >> 1)) % arms.length], r2));
      return Math.max(0, tpl.a[k2] * h2 * US_xEval(XB, r2, 0));
   });
   log("field stars on the spikes left out too: " + excl.nOn + " (" + excl.nBead + " maxima on spike arms kept)");
   profiles(); templates();
   lap("templates2");
   // amplitudes' signal-to-noise
   for (k = 0; k < stars.length; k++) {
      var it2 = items[k], den = 0;
      stars[k].a = tpl.a[k]; stars[k].snr = 0;
      if (!it2) continue;
      for (j = 0; j < arms.length; j++) for (var b = 0; b < it2.nb; b++) {
         var sA = it2.arms[j].sA[b], rr = it2.r0 + b;
         if (sA > 0 && it2.arms[j].A[b] === it2.arms[j].A[b] && rr <= rCap) den += Ps[j][rr] * Ps[j][rr] / (sA * sA);
      }
      stars[k].snr = tpl.a[k] * Math.sqrt(den);
      stars[k].den = den;
      stars[k].chi2 = tpl.chi2[k];
   }
   // unsaturated stars: amplitudes between their own fits and kappa x flux
   var kap = P.fluxPrior > 0 ? US_fluxPrior(stars, P.fluxPrior) : null;
   if (kap) log("unsaturated stars: " + (kap.used ? "" : "no ") + "amplitude prior kappa x flux, kappa " + kap.kappa.toPrecision(4) + " +- " +
                kap.err.toPrecision(2) + " from " + kap.n + " stars, their fits' scatter " + Math.sqrt(kap.infl).toFixed(2) + " x their errors");
   // each star's own departure from the templates (levels per arm, radial tilt)
   var nbrs = US_parallelNeighbours(stars, arms, smax + US_xExt(XB));
   if (P.shapeArm > 0 || P.shapeSlope > 0) {
      var gs = [], nTilt = 0;
      for (k = 0; k < stars.length; k++) {
         var shp = US_starShape(items[k], stars[k], Ps, rCap + 1, P, nbrs[k], stars);
         stars[k].Pk = shp ? shp.Pk : null;
         stars[k].shape = shp ? { d: Array.prototype.slice.call(shp.d).map(function (v) { return +v.toFixed(3); }), g: +shp.g.toFixed(3), zg: +shp.zg.toFixed(1), n: shp.n, nOut: shp.nOut } : null;
         if (shp && stars[k].snr >= P.minSNR) { gs.push(shp.g); if (Math.abs(shp.zg) >= 2) nTilt++; }
      }
      gs.sort(function (p, q) { return p - q; });
      log("own corrections of the templates: " + gs.length + " stars above minSNR, radial tilt " + (gs.length ? gs[0].toFixed(2) + " .. " +
          gs[gs.length >> 1].toFixed(2) + " .. " + gs[gs.length - 1].toFixed(2) : "-") + " (min, median, max), " + nTilt + " beyond 2 sd");
      lap("shapes");
   }
   // the bright stars' own gaps
   for (k = 0; k < stars.length; k++) if (items[k] && stars[k].snr >= P.strongSNR) stars[k].Pk = US_bridgeOwn(items[k], stars[k].Pk || Ps);
   // the spikes' broad wings, measured on the brightest stars against far flanks
   if (P.wings) {
      var wg = US_measureWings(F, stars, arms, Ps, XB, P, excl, fw, sFrac);
      if (wg.W) XB.W = wg.W;
      rep.wings = { used: !!wg.W, tot: wg.tot, z: wg.z, outer: wg.outer, n: wg.n, stars: wg.stars, h: 0.5, W: wg.W ? Array.prototype.slice.call(wg.W.v) : null };
      log("spike wings: " + (wg.W ? "" : "not used, ") + "integral " + wg.tot.toFixed(3) + " of the core's (z " + wg.z.toFixed(1) + ", outer/inner " +
          wg.outer.toFixed(2) + "), " + wg.n + " radial bins of " + wg.stars + " stars");
      lap("wings");
   }
   // subtraction (with a matching kernel per star: all the kernels fitted first, on the frame as measured); a star is
   // subtracted when its own amplitude reaches minSNR or when it has the flux prior
   var nSub = 0, nPix = 0, Ks = [];
   for (k = 0; k < stars.length; k++) {
      var st4 = stars[k];
      Ks.push(P.kernel && items[k] && st4.a > 0 && st4.snr >= P.minSNR ? US_kernelFit(F, st4, arms, st4.Pk || Ps, XB, st4.a, P, items[k]) : null);
   }
   if (P.kernel) lap("kernels");
   // A star with a brighter one next to the line of its arms (close pairs) was measured on both stars' spikes together,
   // and subtracting both would remove the shared light twice: a dark line.  The brighter one goes first, then such a
   // star is measured again on the frame as it stands (amplitude, shape, kernel).  When the brighter
   // star's arm runs within 1 fwhm of its own, the first subtraction has taken light of both: its flux prior is then only
   // a ceiling on what is left.
   var nAgain = 0;
   for (k = 0; k < stars.length; k++) {
      var st3 = stars[k];
      st3.sub = false;
      st3.again = false;
      if (items[k]) {
         var near = Infinity;
         for (j = 0; j < arms.length; j++) for (i = 0; i < nbrs[k][j].length; i++) {
            var nb3 = nbrs[k][j][i], sb = stars[nb3.m];
            if (nb3.m < k && sb.sub && Math.abs(nb3.l) < sb.R + st3.rIn) near = Math.min(near, nb3.t);
         }
         if (near < Infinity) {
            var s3 = US_starArms(F, st3, arms, XB, g, st3.R, false, function (x, y) { return excl(x, y, st3.id); });
            var i3 = { pix: s3.pix, fit: s3.fit, r0: st3.rIn, nb: st3.R - st3.rIn, arms: [] };
            for (j = 0; j < arms.length; j++) i3.arms.push({ A: s3.fit[j].A, sA: s3.fit[j].sA });
            var af = US_ampFit(i3, Ps, rCap + 1, st3.a);
            st3.again = true; st3.aFirst = st3.a; nAgain++;
            st3.snr = af.snr; st3.den = af.den;
            if (st3.prior) {
               var d3 = af.den / kap.infl, ap3 = st3.aPrior, v3 = P.fluxPrior * P.fluxPrior * ap3 * ap3 + kap.err * kap.err * st3.flux * st3.flux;
               st3.a = (af.a * d3 + ap3 / v3) / (d3 + 1 / v3);
               if (near < fw) { st3.a = Math.min(st3.a, af.a); st3.prior = false; }
            } else st3.a = af.a;
            st3.aFit = af.a;
            var h3 = (P.shapeArm > 0 || P.shapeSlope > 0) ? US_starShape(i3, st3, Ps, rCap + 1, P, null, stars) : null;
            st3.Pk = h3 ? h3.Pk : null;
            st3.shape = h3 ? { d: Array.prototype.slice.call(h3.d).map(function (v) { return +v.toFixed(3); }), g: +h3.g.toFixed(3), zg: +h3.zg.toFixed(1), n: h3.n, nOut: h3.nOut } : null;
            Ks[k] = P.kernel && st3.a > 0 && st3.snr >= P.minSNR ? US_kernelFit(F, st3, arms, st3.Pk || Ps, XB, st3.a, P, i3) : null;
         }
      }
      if (!(st3.a > 0) || !(st3.snr >= P.minSNR || st3.prior)) continue;
      nPix += US_subtractStar(F, st3, arms, st3.Pk || Ps, XB, st3.a, P, removed, Ks[k]);
      st3.sub = true;
      nSub++;
   }
   if (P.strong) {
      var cs = stars.filter(function (q) { return q.sub && q.snr >= P.strongSNR; }).sort(function (p, q) { return q.a - p.a; });
      if (cs.length > P.strongStars) cs.length = P.strongStars;
      for (k = 0; k < cs.length; k++) { nPix += US_extraPass(F, cs[k], arms, cs[k].Pk || Ps, XB, P, excl, fw, sFrac, removed); cs[k].strong = true; }
      log("extra pass on the " + cs.length + " brightest stars");
      rep.nStrong = cs.length;
   }
   rep.kernels = Ks.map(function (K) { return K ? K.map(function (segs) { return segs.map(function (sg) { return { c: sg.c, m: Array.prototype.slice.call(sg.m).map(function (x) { return +x.toFixed(4); }) }; }); }) : null; });
   lap("subtract");
   if (nAgain) log(nAgain + " stars beside a brighter one's arm measured again after its subtraction");
   log("spikes subtracted around " + nSub + " stars (" + nPix + " pixel changes); templates from " + sm.map(function (q) { return q.start; }).join(", ") + " px to " +
       sm.map(function (q) { return q.end; }).join(", ") + " px; " + times.subtract.toFixed(1) + " s");
   rep.n = arms.length;
   rep.arms = arms.map(function (q) { return q.phi * 180 / Math.PI; });
   rep.stars = stars.map(function (q) {
      return { id: q.id, x: q.x, y: q.y, cx: q.cx, cy: q.cy, sat: q.sat, rs: q.rs, rc: q.rc, rIn: q.rIn, R: q.R, flux: q.flux,
               e: q.e, a: q.a, snr: q.snr, chi2: q.chi2, aFit: q.aFit, aPrior: q.aPrior, prior: !!q.prior, sub: !!q.sub, again: !!q.again, aFirst: q.aFirst, shape: q.shape || null };
   });
   rep.kappa = kap;
   rep.templates = sm.map(function (q, jj) { return { P: Array.prototype.slice.call(q.P, 0, q.end + 2), raw: Array.prototype.slice.call(tpl.P[jj], 0, q.end + 2), w: Array.prototype.slice.call(tpl.wP[jj], 0, q.end + 2), end: q.end, start: q.start, first: q.first }; });
   rep.cross = { edges: edges, good: XB.good, diag: XB.diag, h: 0.25, tabs: XB.tabs.map(function (t) { return Array.prototype.slice.call(t.v); }) };
   rep.nSub = nSub; rep.nPix = nPix;
   rep.geo = { sCore: sCore, smax: smax, sFrac: sFrac, quad: g.quad, rCap: rCap, lsf: lsf };
   rep._ctx = { F: F, S: S, stars: stars, arms: arms, Ps: Ps, XB: XB, excl: excl, items: items, tpl: tpl };
   return rep;
}
var US_VERSION_CORE = "0.5";

// ============================================================================
// ==== CORE END
// ============================================================================


// ============================================================================
// PJSR user interface
// ============================================================================

var US_settingsKey = "BlackRig/Unspike/v1";
var US_numKeys = ["arms", "satFrac", "brightSigma", "maxStars", "minSNR", "fluxPrior", "tailZ", "strongStars"];
var US_boolKeys = ["kernel", "strong", "wantRemoved", "useBatch"];
var US_strKeys = ["batchDir", "batchOutDir", "batchSuffix"];

// The core's parameters plus those of the interface.
function US_uiDefaults() {
   var P = US_defaults();
   P.wantRemoved = false;     // interactive: the removed spikes as a new image per view
   P.useBatch = false;
   P.batchDir = "";
   P.batchOutDir = "";        // empty: next to the input files
   P.batchSuffix = "_us";
   return P;
}

function US_loadSettings(P) {
   var k = US_settingsKey + "/", i, v;
   for (i = 0; i < US_numKeys.length; i++) {
      v = Settings.read(k + US_numKeys[i], DataType_Double);
      if (Settings.lastReadOK && v !== null && v === v) P[US_numKeys[i]] = v;
   }
   for (i = 0; i < US_boolKeys.length; i++) {
      v = Settings.read(k + US_boolKeys[i], DataType_Boolean);
      if (Settings.lastReadOK && v !== null) P[US_boolKeys[i]] = v;
   }
   for (i = 0; i < US_strKeys.length; i++) {
      v = Settings.read(k + US_strKeys[i], DataType_String);
      if (Settings.lastReadOK && v !== null) P[US_strKeys[i]] = v;
   }
}

function US_saveSettings(P) {
   var k = US_settingsKey + "/", i;
   for (i = 0; i < US_numKeys.length; i++) Settings.write(k + US_numKeys[i], DataType_Double, P[US_numKeys[i]]);
   for (i = 0; i < US_boolKeys.length; i++) Settings.write(k + US_boolKeys[i], DataType_Boolean, P[US_boolKeys[i]]);
   for (i = 0; i < US_strKeys.length; i++) Settings.write(k + US_strKeys[i], DataType_String, P[US_strKeys[i]]);
}

// Samples of one channel as a Float32Array (Array fallback).
function US_readChannel(image, c) {
   var r = new Rect(0, 0, image.width, image.height), a = new Float32Array(image.width * image.height);
   try { image.getSamples(a, r, c); return a; }
   catch (e) {
      var t = [], i;
      image.getSamples(t, r, c);
      for (i = 0; i < t.length; i++) a[i] = t[i];
      return a;
   }
}

function US_writeChannel(image, a, c) {
   var r = new Rect(0, 0, image.width, image.height);
   try { image.setSamples(a, r, c); }
   catch (e) {
      var t = new Array(a.length), i;
      for (i = 0; i < a.length; i++) t[i] = a[i];
      image.setSamples(t, r, c);
   }
}

// New 32-bit float window holding data (diagnostic, no undo).
function US_showImage(id, data, W, H) {
   var win = new ImageWindow(W, H, 1, 32, true, false, id);
   win.mainView.beginProcess(UndoFlag_NoSwapFile);
   US_writeChannel(win.mainView.image, data, 0);
   win.mainView.endProcess();
   win.show();
   return win;
}

function US_writeText(path, text) {
   try { File.writeTextFile(path, text); return; } catch (e) {}
   var f = new File;
   f.createForWriting(path);
   f.outText(text);
   f.close();
}

// HISTORY keywords in 70-character pieces.
function US_writeHistory(view, P, st) {
   var full = "Unspike v" + US_VERSION + " arms=" + (P.arms ? P.arms : "auto") + (P.kernel ? " kernel" : "") + (P.strong ? " extra=" + P.strongStars : "") +
              " prior=" + P.fluxPrior + " tail=" + P.tailZ + " minSNR=" + P.minSNR + " maxStars=" + P.maxStars +
              " bright=" + P.brightSigma + " sat=" + P.satFrac + " | " + st.summary;
   var kw = view.window.keywords;
   while (full.length > 0) { kw.push(new FITSKeyword("HISTORY", "", full.substring(0, 70))); full = full.substring(70); }
   view.window.keywords = kw;
}

// Processes every channel of a view in place (the caller wraps it in beginProcess / endProcess).
// Returns {nPix, nSub, arms, summary, aborted}.
function US_processView(view, P, log, wantRemoved) {
   var img = view.image, W = img.width, H = img.height, nCh = img.numberOfChannels, ch, i;
   var st = { nPix: 0, nSub: 0, arms: "", summary: "", aborted: false }, parts = [];
   for (ch = 0; ch < nCh; ch++) {
      if (nCh > 1) log("--- channel " + ch + " ---");
      var A = US_readChannel(img, ch), removed = wantRemoved ? new Float32Array(W * H) : null;
      var t0 = Date.now(), rep = US_unspike(A, W, H, P, log, removed);
      if (rep.nPix > 0) {
         for (i = 0; i < A.length; i++) if (A[i] < 0) A[i] = 0;
         US_writeChannel(img, A, ch);
      }
      var arms = rep.n ? rep.arms.map(function (a) { return a.toFixed(2); }).join(" ") : "none";
      st.nPix += rep.nPix || 0; st.nSub += rep.nSub || 0;
      if (!st.arms) st.arms = arms;
      parts.push((nCh > 1 ? "ch" + ch + ": " : "") + (rep.n ? rep.n + " arms (" + arms + " deg), " + rep.nSub + " stars, " +
                 rep.nPix + " px" : "no spike pattern"));
      log("channel time " + ((Date.now() - t0) / 1000).toFixed(1) + " s");
      if (removed && rep.nPix > 0) US_showImage(view.id + "_spikes" + (nCh > 1 ? "_ch" + ch : ""), removed, W, H);
      A = null; removed = null; rep = null;
      processEvents();
      if (console.abortRequested) { st.aborted = true; break; }
   }
   st.summary = parts.join("; ");
   US_writeHistory(view, P, st);
   return st;
}

// Open images, in place with undo (Ctrl+Z, History Explorer).
function US_runViews(ids, P) {
   var log = function (m) { console.writeln(m); }, i;
   console.show();
   log("Unspike v" + US_VERSION + ": " + ids.length + " image(s)");
   for (i = 0; i < ids.length; i++) {
      var view = View.viewById(ids[i]);
      if (view.isNull) { log("WARNING: view not found: " + ids[i]); continue; }
      log("\n=== " + (i + 1) + "/" + ids.length + ": " + ids[i] + " ===");
      var t0 = Date.now(), st = null;
      view.beginProcess(UndoFlag_DefaultMode);
      try { st = US_processView(view, P, log, P.wantRemoved); }
      finally { view.endProcess(); }
      log(st.summary + "; " + ((Date.now() - t0) / 1000).toFixed(1) + " s.  Undo with Ctrl+Z.");
      if (st.aborted || console.abortRequested) { log("Aborted."); break; }
   }
   log("\nDone.");
}

// Image files of a folder (FITS, XISF), without the outputs of a previous run (their names hold the suffix).
function US_listFiles(dir, suffix) {
   var out = [], ff = new FileFind;
   if (ff.begin(dir + "/" + "*")) {   // never write slash-star: the PJSR preprocessor reads it as a comment
      do {
         if (ff.isDirectory) continue;
         var nm = ff.name, ext = File.extractExtension(nm).toLowerCase();
         if (suffix.length > 0 && File.extractName(nm).indexOf(suffix) >= 0) continue;
         if (ext === ".xisf" || ext === ".fit" || ext === ".fits" || ext === ".fts") out.push(dir + "/" + nm);
      } while (ff.next());
   }
   out.sort();
   return out;
}

// Files: open, process, save with the suffix (in the output folder or next to the input), close.  The originals are
// never modified.  A CSV report goes to the output folder.
function US_runBatch(files, outDir, P) {
   var log = function (m) { console.writeln(m); }, rows = ["file,arms,stars,pixels,seconds,result"], i, k;
   console.show();
   log("Unspike v" + US_VERSION + " batch: " + files.length + " file(s), output " + (outDir || "next to the inputs"));
   if (outDir && !File.directoryExists(outDir)) File.createDirectory(outDir, true);
   for (i = 0; i < files.length; i++) {
      log("\n=== " + (i + 1) + "/" + files.length + ": " + files[i] + " ===");
      var wins = ImageWindow.open(files[i]);
      if (!wins || wins.length === 0) { log("WARNING: could not open " + files[i]); rows.push('"' + files[i] + '",,,,,"not opened"'); continue; }
      var win = wins[0];
      for (k = 1; k < wins.length; k++) wins[k].forceClose();
      var t0 = Date.now(), st = null;
      try {
         win.mainView.beginProcess(UndoFlag_NoSwapFile);
         try { st = US_processView(win.mainView, P, log, false); }
         finally { win.mainView.endProcess(); }
         var dir = outDir || (File.extractDrive(files[i]) + File.extractDirectory(files[i]));
         var outPath = dir + "/" + File.extractName(files[i]) + P.batchSuffix + File.extractExtension(files[i]);
         win.saveAs(outPath, false, false, false, false);
         var sec = ((Date.now() - t0) / 1000).toFixed(1);
         log(st.summary + "; " + sec + " s; saved " + outPath);
         rows.push('"' + File.extractName(files[i]) + File.extractExtension(files[i]) + '","' + st.arms + '",' + st.nSub + "," + st.nPix + "," + sec + ',"' + st.summary + '"');
      } catch (e) {
         log("ERROR on " + files[i] + ": " + e.message);
         rows.push('"' + files[i] + '",,,,,"error: ' + String(e.message).replace(/"/g, "'") + '"');
      }
      win.forceClose();
      try { gc(); } catch (e2) {}
      processEvents();
      if ((st && st.aborted) || console.abortRequested) { log("Aborted."); break; }
   }
   var rp = (outDir || File.extractDrive(files[0]) + File.extractDirectory(files[0])) + "/Unspike_report.csv";
   try { US_writeText(rp, rows.join("\n") + "\n"); log("\nReport: " + rp); }
   catch (e3) { log("WARNING: could not write the report " + rp + ": " + e3.message); }
   log("Batch done.");
}

function US_Dialog() {
   this.__base__ = Dialog;
   this.__base__();
   var d = this;
   this.windowTitle = "Unspike v" + US_VERSION;
   this.minWidth = 540;

   function numCtrl(parent, label, lo, hi, prec, steps, tip) {
      var c = new NumericControl(parent);
      c.label.text = label;
      c.label.minWidth = 210;
      c.setRange(lo, hi);
      c.slider.setRange(0, steps);
      c.setPrecision(prec);
      c.toolTip = tip;
      return c;
   }
   function dirRow(parent, label, tip) {
      var row = { sizer: new HorizontalSizer };
      row.label = new Label(parent);
      row.label.text = label;
      row.label.minWidth = 110;
      row.label.textAlignment = TextAlign_Right | TextAlign_VertCenter;
      row.edit = new Edit(parent);
      row.edit.toolTip = tip;
      row.button = new ToolButton(parent);
      row.button.icon = d.scaledResource(":/icons/select-file.png");
      row.button.setScaledFixedSize(22, 22);
      row.button.toolTip = "Select the folder";
      row.button.onClick = function () {
         var gd = new GetDirectoryDialog;
         gd.caption = label;
         if (row.edit.text.length > 0) gd.initialPath = row.edit.text;
         if (gd.execute()) row.edit.text = gd.directory;
      };
      row.sizer.spacing = 4;
      row.sizer.add(row.label);
      row.sizer.add(row.edit, 100);
      row.sizer.add(row.button);
      return row;
   }

   this.helpLabel = new Label(this);
   this.helpLabel.frameStyle = FrameStyle_Box;
   this.helpLabel.margin = 6;
   this.helpLabel.wordWrapping = true;
   this.helpLabel.useRichText = true;
   this.helpLabel.text = "<b>Unspike v" + US_VERSION + "</b>: removes the diffraction spikes of stars from calibrated sub-exposures " +
      "before registration (mono or debayered, not CFA).  In each frame the spike arms, their radial template and their " +
      "width are measured on the stars themselves and subtracted; no optical model.  Saturated cores are left as they are.";

   // ---- open images ----
   this.viewLabel = new Label(this);
   this.viewLabel.text = "Open images (modified in place, undoable):";
   this.viewTree = new TreeBox(this);
   this.viewTree.multipleSelection = true;
   this.viewTree.headerVisible = false;
   this.viewTree.numberOfColumns = 1;
   this.viewTree.setMinSize(400, 110);
   var wins = ImageWindow.windows, act = ImageWindow.activeWindow, vi;
   for (vi = 0; vi < wins.length; vi++) {
      var node = new TreeBoxNode(this.viewTree);
      node.setText(0, wins[vi].mainView.id);
      if (!act.isNull && wins[vi].mainView.id === act.mainView.id) node.selected = true;
   }

   // ---- batch ----
   this.batchGroup = new GroupBox(this);
   this.batchGroup.title = "Batch";
   this.batchCheck = new CheckBox(this.batchGroup);
   this.batchCheck.text = "Process the image files of a folder instead (originals kept)";
   this.inRow = dirRow(this.batchGroup, "Input folder:", "Folder of calibrated sub-exposures (.xisf, .fit, .fits, .fts).");
   this.outRow = dirRow(this.batchGroup, "Output folder:", "Where the results go; empty: next to the input files.");
   this.suffixLabel = new Label(this.batchGroup);
   this.suffixLabel.text = "Suffix:";
   this.suffixLabel.minWidth = 110;
   this.suffixLabel.textAlignment = TextAlign_Right | TextAlign_VertCenter;
   this.suffixEdit = new Edit(this.batchGroup);
   this.suffixEdit.toolTip = "Added to the file names of the results; input files whose names hold it are skipped.";
   this.suffixSizer = new HorizontalSizer;
   this.suffixSizer.spacing = 4;
   this.suffixSizer.add(this.suffixLabel);
   this.suffixSizer.add(this.suffixEdit);
   this.suffixSizer.addStretch();
   this.batchCheck.onCheck = function (on) {
      d.inRow.edit.enabled = d.inRow.button.enabled = on;
      d.outRow.edit.enabled = d.outRow.button.enabled = on;
      d.suffixEdit.enabled = on;
      d.viewTree.enabled = !on;
      d.removedCheck.enabled = !on;
   };
   this.batchGroup.sizer = new VerticalSizer;
   this.batchGroup.sizer.margin = 6;
   this.batchGroup.sizer.spacing = 4;
   this.batchGroup.sizer.add(this.batchCheck);
   this.batchGroup.sizer.add(this.inRow.sizer);
   this.batchGroup.sizer.add(this.outRow.sizer);
   this.batchGroup.sizer.add(this.suffixSizer);

   // ---- parameters ----
   this.parGroup = new GroupBox(this);
   this.parGroup.title = "Spikes";
   this.armsLabel = new Label(this.parGroup);
   this.armsLabel.text = "Spike arms:";
   this.armsLabel.minWidth = 210;
   this.armsLabel.textAlignment = TextAlign_Right | TextAlign_VertCenter;
   this.armsCombo = new ComboBox(this.parGroup);
   this.armsCombo.addItem("Found in each frame (4 or 6)");
   this.armsCombo.addItem("4 (90 degrees apart)");
   this.armsCombo.addItem("6 (60 degrees apart)");
   this.armsCombo.toolTip = "Number of spike arms of the optics; found in each frame by default.";
   this.armsSizer = new HorizontalSizer;
   this.armsSizer.spacing = 4;
   this.armsSizer.add(this.armsLabel);
   this.armsSizer.add(this.armsCombo);
   this.armsSizer.addStretch();
   this.kernelCheck = new CheckBox(this.parGroup);
   this.kernelCheck.text = "Adaptive subtraction (a matching kernel per star, arm and radius)";
   this.kernelCheck.toolTip = "Fits each star's own amplitude, position and width of its spikes where they depart from the " +
      "frame's template (a 3 x 3 kernel with priors).  Slower; cleaner near bright stars.";
   this.strongCheck = new CheckBox(this.parGroup);
   this.strongCheck.text = "Work harder on the brightest stars (extra pass)";
   this.strongCheck.toolTip = "After the subtraction, measures what is still left along the arms of the brightest stars (a faint " +
      "broad band) against its two sides, and removes it.  At most 35 % of the spike's height at each radius.  Useful on " +
      "stacked images, where the band stands out of the low noise.  Nebulosity running exactly along an arm can be " +
      "weakened a little.";
   this.strongCtrl = numCtrl(this.parGroup, "Stars in the extra pass (at most):", 1, 30, 0, 29,
      "The extra pass is made on the brightest stars, when their spikes reach a signal-to-noise ratio of 50.");
   this.strongCheck.onCheck = function (c) { d.strongCtrl.enabled = c; };
   this.priorCheck = new CheckBox(this.parGroup);
   this.priorCheck.text = "Unsaturated stars: spike amplitude from their flux";
   this.priorCheck.toolTip = "The spikes of an unsaturated star are its flux times one constant of the frame: the faint " +
      "stars, whose own spikes are below the noise of one frame but add up in the stack, are subtracted too.";
   this.maxStarsCtrl = numCtrl(this.parGroup, "Stars measured (at most):", 5, 300, 0, 295,
      "The brightest stars whose spikes are measured and subtracted.");
   this.brightCtrl = numCtrl(this.parGroup, "Bright star threshold (noise sd):", 20, 2000, 0, 1980,
      "Stars whose peak stands this many noise sd above their surroundings are measured.");
   this.minSNRCtrl = numCtrl(this.parGroup, "Minimum spike signal-to-noise:", 1, 20, 1, 190,
      "A star without the flux prior is subtracted when its spikes reach this signal-to-noise ratio.");
   this.tailCtrl = numCtrl(this.parGroup, "Template tail significance (sd):", 1, 4, 1, 30,
      "The radial templates continue outwards while their local level reaches this many sd (they start at 4).  " +
      "Lower keeps more of the faint tails, which add up in the stack.");
   this.satCtrl = numCtrl(this.parGroup, "Saturation (fraction of the maximum):", 0.5, 1, 2, 50,
      "Pixels at or above this fraction of the frame's maximum (when it has a flat top) are never changed.");
   this.parGroup.sizer = new VerticalSizer;
   this.parGroup.sizer.margin = 6;
   this.parGroup.sizer.spacing = 4;
   this.parGroup.sizer.add(this.armsSizer);
   this.parGroup.sizer.add(this.kernelCheck);
   this.parGroup.sizer.add(this.strongCheck);
   this.parGroup.sizer.add(this.strongCtrl);
   this.parGroup.sizer.add(this.priorCheck);
   this.parGroup.sizer.add(this.maxStarsCtrl);
   this.parGroup.sizer.add(this.brightCtrl);
   this.parGroup.sizer.add(this.minSNRCtrl);
   this.parGroup.sizer.add(this.tailCtrl);
   this.parGroup.sizer.add(this.satCtrl);

   this.removedCheck = new CheckBox(this);
   this.removedCheck.text = "Show the removed spikes (a new image per processed image)";

   this.setParams = function (P) {
      d.armsCombo.currentItem = P.arms === 4 ? 1 : (P.arms === 6 ? 2 : 0);
      d.kernelCheck.checked = !!P.kernel;
      d.strongCheck.checked = !!P.strong;
      d.strongCtrl.setValue(P.strongStars);
      d.strongCtrl.enabled = !!P.strong;
      d.priorCheck.checked = P.fluxPrior > 0;
      d.maxStarsCtrl.setValue(P.maxStars);
      d.brightCtrl.setValue(P.brightSigma);
      d.minSNRCtrl.setValue(P.minSNR);
      d.tailCtrl.setValue(P.tailZ);
      d.satCtrl.setValue(P.satFrac);
      d.removedCheck.checked = !!P.wantRemoved;
      d.batchCheck.checked = !!P.useBatch;
      d.inRow.edit.text = P.batchDir;
      d.outRow.edit.text = P.batchOutDir;
      d.suffixEdit.text = P.batchSuffix;
      d.batchCheck.onCheck(d.batchCheck.checked);
   };
   this.getParams = function (P) {
      P.arms = [0, 4, 6][d.armsCombo.currentItem];
      P.kernel = d.kernelCheck.checked;
      P.strong = d.strongCheck.checked;
      P.strongStars = Math.round(d.strongCtrl.value);
      P.fluxPrior = d.priorCheck.checked ? US_defaults().fluxPrior : 0;
      P.maxStars = Math.round(d.maxStarsCtrl.value);
      P.brightSigma = d.brightCtrl.value;
      P.minSNR = d.minSNRCtrl.value;
      P.tailZ = d.tailCtrl.value;
      P.satFrac = d.satCtrl.value;
      P.wantRemoved = d.removedCheck.checked;
      P.useBatch = d.batchCheck.checked;
      P.batchDir = d.inRow.edit.text;
      P.batchOutDir = d.outRow.edit.text;
      P.batchSuffix = d.suffixEdit.text;
   };

   this.okButton = new PushButton(this);
   this.okButton.text = "Execute";
   this.okButton.icon = this.scaledResource(":/icons/power.png");
   this.okButton.onClick = function () { d.ok(); };
   this.cancelButton = new PushButton(this);
   this.cancelButton.text = "Cancel";
   this.cancelButton.icon = this.scaledResource(":/icons/cancel.png");
   this.cancelButton.onClick = function () { d.cancel(); };
   this.resetButton = new PushButton(this);
   this.resetButton.text = "Reset";
   this.resetButton.toolTip = "All parameters back to their defaults (the folders are kept).";
   this.resetButton.onClick = function () {
      var Q = US_uiDefaults();
      Q.batchDir = d.inRow.edit.text; Q.batchOutDir = d.outRow.edit.text; Q.useBatch = d.batchCheck.checked;
      d.setParams(Q);
   };
   this.buttonSizer = new HorizontalSizer;
   this.buttonSizer.spacing = 6;
   this.buttonSizer.add(this.resetButton);
   this.buttonSizer.addStretch();
   this.buttonSizer.add(this.okButton);
   this.buttonSizer.add(this.cancelButton);

   this.sizer = new VerticalSizer;
   this.sizer.margin = 8;
   this.sizer.spacing = 6;
   this.sizer.add(this.helpLabel);
   this.sizer.add(this.viewLabel);
   this.sizer.add(this.viewTree);
   this.sizer.add(this.batchGroup);
   this.sizer.add(this.parGroup);
   this.sizer.add(this.removedCheck);
   this.sizer.addSpacing(4);
   this.sizer.add(this.buttonSizer);
   this.adjustToContents();
}
US_Dialog.prototype = new Dialog;

function main() {
   var P = US_uiDefaults();
   US_loadSettings(P);
   var dlg = new US_Dialog();
   dlg.setParams(P);
   if (!dlg.execute()) return;
   dlg.getParams(P);
   US_saveSettings(P);
   if (P.useBatch) {
      var dir = P.batchDir.replace(/[\\\/]+$/, "");
      if (!dir.length || !File.directoryExists(dir)) { console.criticalln("Unspike: no input folder " + P.batchDir); return; }
      var files = US_listFiles(dir, P.batchSuffix);
      if (!files.length) { console.criticalln("Unspike: no FITS or XISF file in " + dir); return; }
      US_runBatch(files, P.batchOutDir.replace(/[\\\/]+$/, ""), P);
   } else {
      var ids = [], i;
      for (i = 0; i < dlg.viewTree.numberOfChildren; i++) if (dlg.viewTree.child(i).selected) ids.push(dlg.viewTree.child(i).text(0));
      if (!ids.length) { console.criticalln("Unspike: no image selected."); return; }
      US_runViews(ids, P);
   }
}

main();
