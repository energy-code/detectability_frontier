// Check frontier.js against values computed by detectability_frontier.py (golden.js).
// The Python works in mGy and Gy^-1 with p = 0.20; each case maps onto the
// unit-free forms (D = N*p, theta = beta*Zrms).
// Node:    node web/test_frontier.js
// Browser: index.html calls runGolden() on load and shows a warning on any failure.

function runGolden(F, G) {
  var TOL = 1e-9, failures = [], n = 0, P = G.constants.P_BASE, K = G.constants.K;
  function check(name, got, want) {
    n++;
    var rel = Math.abs(got - want) / Math.max(Math.abs(want), 1e-300);
    if (!(rel <= TOL)) failures.push(name + ": got " + got + ", want " + want + " (rel " + rel.toExponential(2) + ")");
  }
  check("K", F.K, K);
  G.K_of.forEach(function (r) { check("K_of(" + r[0] + "," + r[1] + ")", F.K_of(r[0], r[1]), r[2]); });
  G.floor_mGy.forEach(function (r) {            // floor_mGy(beta, N, p, K_of(alpha, power))
    check("floor_mGy(" + r.slice(0, 5) + ")", 1e3 * F.exposure_min(r[0], r[1] * r[2], F.K_of(r[3], r[4])), r[5]);
  });
  G.n_required.forEach(function (r) {           // n_required(Zrms_mGy * 1e-3, beta)
    check("n_required(" + r[0] + "mGy," + r[1] + ")", F.people_required(r[0] * 1e-3 * r[1], P, K), r[2]);
  });
  G.min_dose_mGy.forEach(function (r) {         // min_dose_mGy(N, beta)
    check("min_dose_mGy(" + r[0] + "," + r[1] + ")", 1e3 * F.exposure_min(r[1], r[0] * P, K), r[2]);
  });
  G.max_hidden_rate.forEach(function (r) {      // max_hidden_rate(N)
    check("max_hidden_rate(" + r[0] + ")", F.theta_min(r[0] * P, K), r[1]);
  });
  G.zrms_from_ci.forEach(function (r) {         // 90% CI, as in the Python
    check("se_from_ci(" + r[1] + "," + r[2] + ")", F.se_from_ci(r[1], r[2]), r[3]);
    check("zrms_from_ci(" + r[0] + ")", F.zrms_from_ci(r[0], r[1], r[2]), r[4]);
  });
  // Solving the frontier for one quantity and back recovers the input.
  [[2e4, 3.1, 0.05, 0.8], [7e7, 0.02, 0.01, 0.95], [150, 40, 0.025, 0.7]].forEach(function (c) {
    var Kv = F.K_of(c[2], c[3]), th = F.theta_min(c[0], Kv);
    check("events_required(theta_min(D)) = D", F.events_required(th, Kv), c[0]);
    check("beta_min * Zrms = theta_min", F.beta_min(c[0], c[1], Kv) * c[1], th);
    check("exposure_min(beta_min) = Zrms", F.exposure_min(F.beta_min(c[0], c[1], Kv), c[0], Kv), c[1]);
  });
  return { n: n, failures: failures };
}

if (typeof module !== "undefined" && require.main === module) {
  var path = require("path");
  var res = runGolden(require(path.join(__dirname, "frontier.js")), require(path.join(__dirname, "golden.js")));
  res.failures.forEach(function (f) { console.error("FAIL " + f); });
  console.log(res.n + " checks, " + res.failures.length + " failures");
  process.exit(res.failures.length ? 1 : 0);
}
if (typeof module !== "undefined") module.exports = runGolden;
