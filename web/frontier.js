// Detectability frontier for the linear excess-relative-rate estimator class:
// JavaScript port of the closed forms in detectability_frontier.py, in
// unit-free form. Checked against the Python by test_frontier.js (golden.js).
//
// Frontier:  K^2 = D * theta^2,   K = z(1 - alpha) + z(power)
//   D      expected outcome events (= N * p: people x baseline risk over follow-up)
//   theta  relative effect = beta * Zrms, the excess relative rate at the
//          event-weighted RMS exposure. The exposure unit cancels.

var Frontier = (function () {
  "use strict";

  // --- conventions (as in detectability_frontier.py) ------------------------
  var ALPHA_1SIDED = 0.05, POWER = 0.80, P_BASE = 0.20;

  // --- standard normal quantile (Wichura AS241, double precision) -------------
  function poly(c, x) {
    var s = 0;
    for (var i = c.length - 1; i >= 0; i--) s = s * x + c[i];
    return s;
  }
  var A = [3.387132872796366608, 133.14166789178437745, 1971.5909503065514427, 13731.693765509461125,
           45921.953931549871457, 67265.770927008700853, 33430.575583588128105, 2509.0809287301226727];
  var B = [1, 42.313330701600911252, 687.1870074920579083, 5394.1960214247511077,
           21213.794301586595867, 39307.89580009271061, 28729.085735721942674, 5226.495278852545925];
  var C = [1.42343711074968357734, 4.6303378461565452959, 5.7694972214606914055, 3.64784832476320460504,
           1.27045825245236838258, 0.24178072517745061177, 0.0227238449892691845833, 7.7454501427834140764e-4];
  var D = [1, 2.05319162663775882187, 1.6763848301838038494, 0.68976733498510000455,
           0.14810397642748007459, 0.0151986665636164571966, 5.475938084995344946e-4, 1.05075007164441684324e-9];
  var E = [6.6579046435011037772, 5.4637849111641143699, 1.7848265399172913358, 0.29656057182850489123,
           0.026532189526576123093, 0.0012426609473880784386, 2.71155556874348757815e-5, 2.01033439929228813265e-7];
  var F = [1, 0.59983220655588793769, 0.13692988092273580531, 0.0148753612908506148525,
           7.868691311456132591e-4, 1.8463183175100546818e-5, 1.4215117583164458887e-7, 2.04426310338993978564e-15];

  function normPpf(p) {
    if (!(p > 0 && p < 1)) return NaN;
    var q = p - 0.5, r, x;
    if (Math.abs(q) <= 0.425) {
      r = 0.180625 - q * q;
      return q * poly(A, r) / poly(B, r);
    }
    r = Math.sqrt(-Math.log(q < 0 ? p : 1 - p));
    if (r <= 5) { r -= 1.6; x = poly(C, r) / poly(D, r); }
    else        { r -= 5;   x = poly(E, r) / poly(F, r); }
    return q < 0 ? -x : x;
  }

  // --- the frontier, solved for each quantity -----------------------------------
  function K_of(alpha, power)             { return normPpf(1 - alpha) + normPpf(power); }
  function theta_min(Dv, Kv)              { return Kv / Math.sqrt(Dv); }           // = max_hidden_rate
  function events_required(theta, Kv)     { return Math.pow(Kv / theta, 2); }
  function people_required(theta, p, Kv)  { return events_required(theta, Kv) / p; } // = n_required
  function beta_min(Dv, zrms, Kv)         { return theta_min(Dv, Kv) / zrms; }     // per exposure unit
  function exposure_min(beta, Dv, Kv)     { return theta_min(Dv, Kv) / beta; }     // = floor_mGy / 1e3

  // --- exposure summaries (any unit) ------------------------------------------------
  function zrms_from_mean_sd(mean, sd)    { return Math.sqrt(mean * mean + sd * sd); }
  function se_from_ci(lo, hi, level) {
    return (hi - lo) / (2 * normPpf(1 - (1 - (level === undefined ? 0.90 : level)) / 2));
  }
  function zrms_from_ci(Dv, lo, hi, level) { return 1 / (se_from_ci(lo, hi, level) * Math.sqrt(Dv)); }

  return {
    ALPHA_1SIDED: ALPHA_1SIDED, POWER: POWER, P_BASE: P_BASE,
    K: K_of(ALPHA_1SIDED, POWER), normPpf: normPpf, K_of: K_of,
    theta_min: theta_min, events_required: events_required, people_required: people_required,
    beta_min: beta_min, exposure_min: exposure_min,
    zrms_from_mean_sd: zrms_from_mean_sd, se_from_ci: se_from_ci, zrms_from_ci: zrms_from_ci
  };
})();

if (typeof module !== "undefined") module.exports = Frontier;
