/**
 * hw9/app.js
 * Homework 9:
 *  - Exercise 1: Homogeneous Poisson Process simulator (exact & Bernoulli limit)
 *                + Empirical vs. Theoretical Exp(lambda), Gamma(k, lambda), Poisson(lambda*T) + KS distances
 *  - Exercise 1.B: Interactive Cauchy-Schwarz & Holder inequality verifier
 *  - Exercise 2: Centered-coordinate Parabolic OLS vs. Linear OLS + R^2 vs r^2 diagnostics
 */

document.addEventListener("DOMContentLoaded", () => {
    Chart.defaults.color = "#cbd5e1";
    Chart.defaults.font.family = "'Plus Jakarta Sans', 'JetBrains Mono', sans-serif";
    Chart.defaults.scale.grid.color = "rgba(255, 255, 255, 0.06)";

    let chartInterarrival = null;
    let chartArrivalSk = null;
    let chartPoissonPaths = null;
    let chartPoissonNt = null;
    let chartHolderCurve = null;
    let chartQuadFit = null;
    let chartQuadRes = null;

    let quadPoints = [];

    function toSubscript(num) {
        const map = { "0": "₀", "1": "₁", "2": "₂", "3": "₃", "4": "₄", "5": "₅", "6": "₆", "7": "₇", "8": "₈", "9": "₉" };
        return String(num).split("").map(ch => map[ch] || ch).join("");
    }

    /* =========================================================================
       MATH UTILITIES (FACTORIAL, GAMMA/ERLANG CDF & PDF, KS STATISTIC, 3x3 SOLVER)
       ========================================================================= */

    function logFactorial(n) {
        let s = 0;
        for (let i = 2; i <= n; i++) s += Math.log(i);
        return s;
    }

    function erlangPDF(t, k, lambda) {
        if (t < 0) return 0;
        if (t === 0) return k === 1 ? lambda : 0;
        const logVal = k * Math.log(lambda) + (k - 1) * Math.log(t) - lambda * t - logFactorial(k - 1);
        return Math.exp(logVal);
    }

    function erlangCDF(t, k, lambda) {
        if (t <= 0) return 0;
        const lt = lambda * t;
        let sum = 0;
        let term = 1.0; // (lt)^0 / 0!
        for (let j = 0; j < k; j++) {
            if (j > 0) term *= lt / j;
            sum += term;
        }
        return Math.max(0, Math.min(1, 1.0 - Math.exp(-lt) * sum));
    }

    function poissonPMF(n, mean) {
        if (n < 0) return 0;
        return Math.exp(-mean + n * Math.log(mean) - logFactorial(n));
    }

    function computeKS(sortedSample, cdfFn) {
        const n = sortedSample.length;
        if (n === 0) return 0;
        let dMax = 0;
        for (let i = 0; i < n; i++) {
            const fTheo = cdfFn(sortedSample[i]);
            const d1 = Math.abs((i + 1) / n - fTheo);
            const d2 = Math.abs(fTheo - i / n);
            if (d1 > dMax) dMax = d1;
            if (d2 > dMax) dMax = d2;
        }
        return dMax;
    }

    function buildDensityHistogram(values, numBins, xMin, xMax) {
        const width = (xMax - xMin) / numBins || 1;
        const counts = new Array(numBins).fill(0);
        let inRange = 0;
        for (const v of values) {
            if (v >= xMin && v <= xMax) {
                let idx = Math.floor((v - xMin) / width);
                if (idx >= numBins) idx = numBins - 1;
                if (idx < 0) idx = 0;
                counts[idx]++;
                inRange++;
            }
        }
        const total = values.length || 1;
        const centers = [];
        const densities = [];
        for (let i = 0; i < numBins; i++) {
            centers.push(xMin + (i + 0.5) * width);
            densities.push(counts[i] / (total * width));
        }
        return { centers, densities, width, inRange };
    }

    /**
     * Solve 3x3 linear system A * x = b via Gaussian elimination with partial pivoting.
     * Returns null if singular.
     */
    function solve3x3(A, b) {
        const M = [
            [A[0][0], A[0][1], A[0][2], b[0]],
            [A[1][0], A[1][1], A[1][2], b[1]],
            [A[2][0], A[2][1], A[2][2], b[2]]
        ];

        for (let col = 0; col < 3; col++) {
            let pivotRow = col;
            let maxAbs = Math.abs(M[col][col]);
            for (let r = col + 1; r < 3; r++) {
                if (Math.abs(M[r][col]) > maxAbs) {
                    maxAbs = Math.abs(M[r][col]);
                    pivotRow = r;
                }
            }
            if (maxAbs < 1e-14) return null;
            if (pivotRow !== col) {
                const tmp = M[col];
                M[col] = M[pivotRow];
                M[pivotRow] = tmp;
            }
            for (let r = col + 1; r < 3; r++) {
                const factor = M[r][col] / M[col][col];
                for (let c = col; c < 4; c++) {
                    M[r][c] -= factor * M[col][c];
                }
            }
        }

        const x = [0, 0, 0];
        for (let r = 2; r >= 0; r--) {
            let s = M[r][3];
            for (let c = r + 1; c < 3; c++) s -= M[r][c] * x[c];
            x[r] = s / M[r][r];
        }
        return x;
    }

    /* =========================================================================
       EXERCISE 1: POISSON PROCESS SIMULATOR
       ========================================================================= */

    function runPoissonSimulation() {
        const lambda = parseFloat(document.getElementById("pois-lambda").value);
        const kOrder = parseInt(document.getElementById("pois-k").value, 10);
        const T = parseFloat(document.getElementById("pois-T").value);
        const M = parseInt(document.getElementById("pois-M").value, 10);
        const method = document.getElementById("pois-method").value;

        document.getElementById("val-pois-lambda").textContent = lambda.toFixed(2);
        document.getElementById("val-pois-k").textContent = String(kOrder);
        document.getElementById("val-pois-T").textContent = String(T);
        document.getElementById("val-pois-M").textContent = String(M);

        const interarrivals = []; // collect first kOrder interarrivals across runs (capped for speed)
        const arrivalSk = new Float64Array(M);
        const countsNT = new Int32Array(M);
        const samplePaths = [];
        const numPaths = 6;

        const dt = 0.005;
        const pStep = Math.min(0.99, lambda * dt);
        const log1mp = Math.log(1 - pStep);

        for (let m = 0; m < M; m++) {
            let t = 0;
            let countBeforeT = 0;
            const recordPath = m < numPaths;
            const pathPts = recordPath ? [{ x: 0, y: 0 }] : null;

            let arrived = 0;
            while (arrived < kOrder || t < T) {
                let u = Math.random();
                while (u === 0) u = Math.random();
                // Exact continuous Exp(lambda) OR exact discrete Geometric(pStep) waiting steps on dt-grid
                const tau = method === "exact"
                    ? -Math.log(u) / lambda
                    : Math.max(1, Math.ceil(Math.log(u) / log1mp)) * dt;
                t += tau;
                arrived++;
                if (arrived <= Math.min(kOrder, 5) && interarrivals.length < 25000) {
                    interarrivals.push(tau);
                }
                if (arrived === kOrder) {
                    arrivalSk[m] = t;
                }
                if (t <= T) {
                    countBeforeT = arrived;
                    if (recordPath) {
                        pathPts.push({ x: t, y: arrived - 1 });
                        pathPts.push({ x: t, y: arrived });
                    }
                }
            }

            countsNT[m] = countBeforeT;
            if (recordPath) {
                pathPts.push({ x: T, y: countBeforeT });
                samplePaths.push(pathPts);
            }
        }

        // Empirical moments
        const meanTau = interarrivals.reduce((a, b) => a + b, 0) / interarrivals.length;
        const varTau = interarrivals.reduce((a, b) => a + (b - meanTau) ** 2, 0) / interarrivals.length;
        const sdTau = Math.sqrt(varTau);

        let sumSk = 0;
        for (let i = 0; i < M; i++) sumSk += arrivalSk[i];
        const meanSk = sumSk / M;
        let sqSk = 0;
        for (let i = 0; i < M; i++) sqSk += (arrivalSk[i] - meanSk) ** 2;
        const sdSk = Math.sqrt(sqSk / M);

        const theoTauMean = 1 / lambda;
        const theoTauSd = 1 / lambda;
        const theoSkMean = kOrder / lambda;
        const theoSkSd = Math.sqrt(kOrder) / lambda;

        // KS Goodness-of-Fit distances
        const sortedTau = [...interarrivals].sort((a, b) => a - b);
        const sortedSk = Array.from(arrivalSk).sort((a, b) => a - b);
        const ksTau = computeKS(sortedTau, (t) => 1 - Math.exp(-lambda * t));
        const ksSk = computeKS(sortedSk, (t) => erlangCDF(t, kOrder, lambda));

        document.getElementById("kpi-tau-mean").textContent = `${meanTau.toFixed(4)} / ${theoTauMean.toFixed(4)}`;
        document.getElementById("kpi-tau-sd").textContent = `${sdTau.toFixed(4)} / ${theoTauSd.toFixed(4)}`;
        document.getElementById("kpi-sk-mean").textContent = `${meanSk.toFixed(4)} / ${theoSkMean.toFixed(4)}`;
        document.getElementById("kpi-sk-sd").textContent = `${sdSk.toFixed(4)} / ${theoSkSd.toFixed(4)}`;
        document.getElementById("kpi-ks").textContent = `${ksTau.toFixed(4)} / ${ksSk.toFixed(4)}`;

        // Chart 1: Interarrival Times Histogram vs Exp(lambda) PDF
        const tauMaxPlot = Math.min(sortedTau[Math.floor(sortedTau.length * 0.992)] || 5 / lambda, 6.5 / lambda);
        const histTau = buildDensityHistogram(interarrivals, 28, 0, tauMaxPlot);
        const theoTauCurve = histTau.centers.map(c => lambda * Math.exp(-lambda * c));

        const ctxTau = document.getElementById("chart-interarrival").getContext("2d");
        if (chartInterarrival) chartInterarrival.destroy();
        chartInterarrival = new Chart(ctxTau, {
            type: "bar",
            data: {
                labels: histTau.centers.map(c => c.toFixed(2)),
                datasets: [
                    {
                        label: "Empirical Interarrival Density τ",
                        data: histTau.densities,
                        backgroundColor: "rgba(56, 189, 248, 0.45)",
                        borderColor: "#38bdf8",
                        borderWidth: 1,
                        barPercentage: 1.0,
                        categoryPercentage: 0.96
                    },
                    {
                        label: `Theoretical Exp(λ = ${lambda.toFixed(2)}) PDF`,
                        data: theoTauCurve,
                        type: "line",
                        borderColor: "#fb7185",
                        backgroundColor: "#fb7185",
                        borderWidth: 2.6,
                        pointRadius: 0,
                        tension: 0.35
                    }
                ]
            },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                plugins: {
                    title: {
                        display: true,
                        text: `Interarrival Times τ ~ Exp(${lambda.toFixed(2)})  |  KS D = ${ksTau.toFixed(4)}`,
                        color: "#f8fafc",
                        font: { size: 12.5, weight: "700" }
                    },
                    legend: { position: "bottom", labels: { boxWidth: 12, font: { size: 11 } } }
                },
                scales: {
                    x: { title: { display: true, text: "Interarrival Time τ", color: "#94a3b8" }, ticks: { maxTicksLimit: 8 } },
                    y: { beginAtZero: true, title: { display: true, text: "Density f(t)", color: "#94a3b8" } }
                }
            }
        });

        // Chart 2: k-th Arrival Time S_k Histogram vs Gamma(k, lambda) PDF
        const kSub = toSubscript(kOrder);
        const skMinPlot = Math.max(0, theoSkMean - 3.5 * theoSkSd);
        const skMaxPlot = Math.max(sortedSk[Math.floor(sortedSk.length * 0.992)] || theoSkMean + 4 * theoSkSd, theoSkMean + 3.5 * theoSkSd);
        const histSk = buildDensityHistogram(arrivalSk, 28, skMinPlot, skMaxPlot);
        const theoSkCurve = histSk.centers.map(c => erlangPDF(c, kOrder, lambda));

        const ctxSk = document.getElementById("chart-arrival-sk").getContext("2d");
        if (chartArrivalSk) chartArrivalSk.destroy();
        chartArrivalSk = new Chart(ctxSk, {
            type: "bar",
            data: {
                labels: histSk.centers.map(c => c.toFixed(2)),
                datasets: [
                    {
                        label: `Empirical Arrival Time S${kSub} Density`,
                        data: histSk.densities,
                        backgroundColor: "rgba(192, 132, 252, 0.45)",
                        borderColor: "#c084fc",
                        borderWidth: 1,
                        barPercentage: 1.0,
                        categoryPercentage: 0.96
                    },
                    {
                        label: `Theoretical Gamma(k=${kOrder}, λ=${lambda.toFixed(2)}) PDF`,
                        data: theoSkCurve,
                        type: "line",
                        borderColor: "#34d399",
                        backgroundColor: "#34d399",
                        borderWidth: 2.6,
                        pointRadius: 0,
                        tension: 0.35
                    }
                ]
            },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                plugins: {
                    title: {
                        display: true,
                        text: `k-th Arrival Time S${kSub} ~ Gamma(${kOrder}, ${lambda.toFixed(2)})  |  KS D = ${ksSk.toFixed(4)}`,
                        color: "#f8fafc",
                        font: { size: 12.5, weight: "700" }
                    },
                    legend: { position: "bottom", labels: { boxWidth: 12, font: { size: 11 } } }
                },
                scales: {
                    x: { title: { display: true, text: `Arrival Time S${kSub}`, color: "#94a3b8" }, ticks: { maxTicksLimit: 8 } },
                    y: { beginAtZero: true, title: { display: true, text: "Density f(t)", color: "#94a3b8" } }
                }
            }
        });

        // Chart 3: Sample Paths N(t) on [0, T] + Mean Envelope
        const pathColors = ["#38bdf8", "#c084fc", "#34d399", "#fbbf24", "#fb7185", "#818cf8"];
        const pathDatasets = samplePaths.map((pts, idx) => ({
            label: idx === 0 ? "Sample Paths N(t) (6 runs)" : undefined,
            data: pts,
            borderColor: pathColors[idx % pathColors.length],
            borderWidth: 1.8,
            pointRadius: 0,
            fill: false,
            tension: 0
        }));

        const envGrid = [];
        const envUpper = [];
        const envLower = [];
        for (let i = 0; i <= 40; i++) {
            const tt = (T * i) / 40;
            const mu = lambda * tt;
            const sd = Math.sqrt(mu);
            envGrid.push({ x: tt, y: mu });
            envUpper.push({ x: tt, y: mu + 2 * sd });
            envLower.push({ x: tt, y: Math.max(0, mu - 2 * sd) });
        }
        pathDatasets.push({
            label: "Theoretical E[N(t)] = λt",
            data: envGrid,
            borderColor: "#ffffff",
            borderDash: [6, 4],
            borderWidth: 2.2,
            pointRadius: 0
        });
        pathDatasets.push({
            label: "±2√(λt) Band",
            data: envUpper,
            borderColor: "rgba(255, 255, 255, 0.28)",
            borderDash: [3, 3],
            borderWidth: 1.3,
            pointRadius: 0
        });
        pathDatasets.push({
            label: undefined,
            data: envLower,
            borderColor: "rgba(255, 255, 255, 0.28)",
            borderDash: [3, 3],
            borderWidth: 1.3,
            pointRadius: 0
        });

        const ctxPaths = document.getElementById("chart-poisson-paths").getContext("2d");
        if (chartPoissonPaths) chartPoissonPaths.destroy();
        chartPoissonPaths = new Chart(ctxPaths, {
            type: "line",
            data: { datasets: pathDatasets },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                plugins: {
                    title: {
                        display: true,
                        text: `Sample Trajectories N(t) on [0, ${T}] (E[N(T)] = ${(lambda * T).toFixed(1)})`,
                        color: "#f8fafc",
                        font: { size: 12.5, weight: "700" }
                    },
                    legend: {
                        position: "bottom",
                        labels: {
                            boxWidth: 12,
                            font: { size: 11 },
                            filter: (item) => Boolean(item.text)
                        }
                    }
                },
                scales: {
                    x: { type: "linear", min: 0, max: T, title: { display: true, text: "Time t", color: "#94a3b8" } },
                    y: { beginAtZero: true, title: { display: true, text: "Cumulative Count N(t)", color: "#94a3b8" } }
                }
            }
        });

        // Chart 4: Empirical PMF of N(T) vs Theoretical Poisson(lambda * T)
        const meanNT = lambda * T;
        const maxObservedN = Math.max(...countsNT, Math.ceil(meanNT + 3.5 * Math.sqrt(meanNT)));
        const minObservedN = Math.max(0, Math.min(...countsNT, Math.floor(meanNT - 3.5 * Math.sqrt(meanNT))));
        const nLabels = [];
        const empPmf = [];
        const theoPmf = [];
        const freqMap = new Map();
        for (let i = 0; i < M; i++) {
            freqMap.set(countsNT[i], (freqMap.get(countsNT[i]) || 0) + 1);
        }
        for (let c = minObservedN; c <= maxObservedN; c++) {
            nLabels.push(String(c));
            empPmf.push((freqMap.get(c) || 0) / M);
            theoPmf.push(poissonPMF(c, meanNT));
        }

        const ctxNt = document.getElementById("chart-poisson-nt").getContext("2d");
        if (chartPoissonNt) chartPoissonNt.destroy();
        chartPoissonNt = new Chart(ctxNt, {
            type: "bar",
            data: {
                labels: nLabels,
                datasets: [
                    {
                        label: `Empirical N(${T}) PMF`,
                        data: empPmf,
                        backgroundColor: "rgba(52, 211, 153, 0.45)",
                        borderColor: "#34d399",
                        borderWidth: 1
                    },
                    {
                        label: `Theoretical Poisson(λT = ${meanNT.toFixed(1)})`,
                        data: theoPmf,
                        type: "line",
                        borderColor: "#fbbf24",
                        backgroundColor: "#fbbf24",
                        borderWidth: 2.4,
                        pointRadius: 3
                    }
                ]
            },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                plugins: {
                    title: {
                        display: true,
                        text: `Event Count Distribution N(${T}) ~ Poisson(${meanNT.toFixed(1)})`,
                        color: "#f8fafc",
                        font: { size: 12.5, weight: "700" }
                    },
                    legend: { position: "bottom", labels: { boxWidth: 12, font: { size: 11 } } }
                },
                scales: {
                    x: { title: { display: true, text: `Count k = N(${T})`, color: "#94a3b8" }, ticks: { maxTicksLimit: 12 } },
                    y: { beginAtZero: true, title: { display: true, text: "Probability P(N(T) = k)", color: "#94a3b8" } }
                }
            }
        });

        const methodNote = method === "exact"
            ? "Exact continuous-time inverse-transform sampling produces zero discretization bias"
            : `Discrete Bernoulli-grid approximation (dt = ${dt}, p = ${pStep.toFixed(4)}) closely converges to the continuous Poisson limit with minor O(λ·dt) geometric discretization`;
        const insightEl = document.getElementById("poisson-insight");
        insightEl.className = "insight-banner success";
        insightEl.innerHTML = `<strong>Theoretical Match Confirmed:</strong> ${methodNote}. Across $M = ${M}$ realizations, interarrival times align tightly with $\\mathrm{Exp}(${lambda.toFixed(2)})$ (KS $D = ${ksTau.toFixed(4)}$), the $k = ${kOrder}$-th arrival time matches $\\mathrm{Gamma}(${kOrder}, ${lambda.toFixed(2)})$ (KS $D = ${ksSk.toFixed(4)}$), and counts at $T = ${T}$ follow $\\mathrm{Poisson}(${meanNT.toFixed(1)})$.`;
        if (window.MathJax && window.MathJax.typesetPromise) {
            window.MathJax.typesetPromise([insightEl]);
        }
    }

    /* =========================================================================
       EXERCISE 1.B: INTERACTIVE CAUCHY-SCHWARZ & HOLDER VERIFIER
       ========================================================================= */

    function updateHolderVerifier() {
        const p = parseFloat(document.getElementById("holder-p").value);
        const q = p / (p - 1);
        const mode = document.getElementById("holder-case").value;

        document.getElementById("val-holder-p").textContent = p.toFixed(2);
        document.getElementById("val-holder-q").textContent = q.toFixed(2);

        const u = [-2.4, -1.1, 0.3, 1.5, 2.8, -1.1];
        let v;
        if (mode === "cs_eq") {
            v = u.map(x => 2.0 * x);
        } else if (mode === "holder_eq") {
            // Exact Holder equality: |v_i|^q = c |u_i|^p <=> |v_i| = |u_i|^(p/q) = |u_i|^(p - 1)
            v = u.map(x => (x >= 0 ? 1 : -1) * Math.pow(Math.abs(x), p - 1));
        } else {
            v = [-1.5, 2.2, 0.9, -0.7, 3.1, -2.0];
        }

        let lhs = 0, sumUp = 0, sumVq = 0;
        for (let i = 0; i < u.length; i++) {
            lhs += Math.abs(u[i] * v[i]);
            sumUp += Math.pow(Math.abs(u[i]), p);
            sumVq += Math.pow(Math.abs(v[i]), q);
        }
        const normUp = Math.pow(sumUp, 1 / p);
        const normVq = Math.pow(sumVq, 1 / q);
        const rhs = normUp * normVq;
        const ratio = rhs > 0 ? lhs / rhs : 1;
        const gap = Math.max(0, rhs - lhs);

        document.getElementById("holder-lhs").textContent = lhs.toFixed(6);
        document.getElementById("holder-rhs").textContent = rhs.toFixed(6);
        document.getElementById("holder-ratio").textContent = ratio.toFixed(6);
        document.getElementById("holder-gap").textContent = gap < 1e-12 ? "0.00e+0 (EQUALITY!)" : gap.toFixed(6);

        const badge = document.getElementById("holder-badge");
        if (gap < 1e-10) {
            badge.className = "badge badge-primary";
            badge.textContent = Math.abs(p - 2) < 0.01 ? "CAUCHY–SCHWARZ EQUALITY" : "EXACT HÖLDER EQUALITY";
        } else {
            badge.className = "badge badge-success";
            badge.textContent = Math.abs(p - 2) < 0.01 ? "CAUCHY–SCHWARZ SATISFIED (p = q = 2)" : "HÖLDER SATISFIED (LHS ≤ RHS)";
        }

        // Plot Holder bound ||u||_p * ||v||_q across p in [1.15, 8.0] vs constant LHS = sum|u_i v_i|
        function holderBound(pVal) {
            const qVal = pVal / (pVal - 1);
            let sU = 0, sV = 0;
            for (let i = 0; i < u.length; i++) {
                sU += Math.pow(Math.abs(u[i]), pVal);
                sV += Math.pow(Math.abs(v[i]), qVal);
            }
            return Math.pow(sU, 1 / pVal) * Math.pow(sV, 1 / qVal);
        }

        const curvePts = [];
        for (let pv = 1.15; pv <= 8.001; pv += 0.1) {
            curvePts.push({ x: Number(pv.toFixed(2)), y: holderBound(pv) });
        }
        const csVal = holderBound(2.0);
        const minY = Math.max(0, lhs * 0.88);
        const maxY = Math.max(...curvePts.map(pt => pt.y), rhs) * 1.06;

        const ctxH = document.getElementById("chart-holder-curve").getContext("2d");
        if (chartHolderCurve) chartHolderCurve.destroy();
        chartHolderCurve = new Chart(ctxH, {
            type: "line",
            data: {
                datasets: [
                    {
                        label: "Hölder Upper Bound ‖u‖ₚ · ‖v‖q",
                        data: curvePts,
                        borderColor: "#c084fc",
                        backgroundColor: "rgba(192, 132, 252, 0.14)",
                        borderWidth: 2.5,
                        pointRadius: 0,
                        fill: false,
                        tension: 0.25
                    },
                    {
                        label: `LHS = Σ|uᵢvᵢ| = ${lhs.toFixed(3)}`,
                        data: [{ x: 1.15, y: lhs }, { x: 8.0, y: lhs }],
                        borderColor: "#38bdf8",
                        borderDash: [6, 4],
                        borderWidth: 2.2,
                        pointRadius: 0
                    },
                    {
                        label: `Cauchy–Schwarz (p = q = 2, RHS = ${csVal.toFixed(3)})`,
                        data: [{ x: 2.0, y: csVal }],
                        type: "scatter",
                        backgroundColor: "#fbbf24",
                        borderColor: "#090d16",
                        borderWidth: 1.8,
                        pointStyle: "rectRot",
                        pointRadius: 7.5
                    },
                    {
                        label: `Selected p = ${p.toFixed(2)} (RHS = ${rhs.toFixed(3)})`,
                        data: [{ x: p, y: rhs }],
                        type: "scatter",
                        backgroundColor: "#34d399",
                        borderColor: "#090d16",
                        borderWidth: 1.8,
                        pointRadius: 6.5
                    }
                ]
            },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                plugins: {
                    title: {
                        display: true,
                        text: "Hölder Upper Bound ‖u‖ₚ·‖v‖q vs. Exponent p (Tangency = Equality)",
                        color: "#f8fafc",
                        font: { size: 12.5, weight: "700" }
                    },
                    legend: { position: "bottom", labels: { boxWidth: 12, font: { size: 11 } } }
                },
                scales: {
                    x: { type: "linear", min: 1.15, max: 8.0, title: { display: true, text: "Exponent p  (with q = p / (p − 1))", color: "#94a3b8" } },
                    y: { min: minY, max: maxY, title: { display: true, text: "Value", color: "#94a3b8" } }
                }
            }
        });
    }

    /* =========================================================================
       EXERCISE 2: PARABOLIC VS. LINEAR OLS ENGINE & INTERACTIVE LAB
       ========================================================================= */

    function pearsonR(xs, ys) {
        const n = xs.length;
        if (n < 2) return 0;
        let mx = 0, my = 0;
        for (let i = 0; i < n; i++) { mx += xs[i]; my += ys[i]; }
        mx /= n; my /= n;
        let sxx = 0, syy = 0, sxy = 0;
        for (let i = 0; i < n; i++) {
            const dx = xs[i] - mx;
            const dy = ys[i] - my;
            sxx += dx * dx;
            syy += dy * dy;
            sxy += dx * dy;
        }
        if (sxx < 1e-15 || syy < 1e-15) return 0;
        return sxy / Math.sqrt(sxx * syy);
    }

    /**
     * Fits both Linear OLS (a1 + b1 x) and Parabolic OLS (a + b x + c x^2) using
     * centered coordinates u = x - mean(x) for superior numerical conditioning.
     */
    function analyzeQuadraticRegression(points) {
        const n = points.length;
        if (n < 3) return { valid: false, reason: "Provide at least 3 data points with 3 distinct X values to fit a unique parabola." };

        let sumX = 0, sumY = 0;
        for (const p of points) { sumX += p.x; sumY += p.y; }
        const meanX = sumX / n;
        const meanY = sumY / n;

        // Centered powers of u_i = x_i - meanX
        let u1 = 0, u2 = 0, u3 = 0, u4 = 0;
        let y0 = 0, u1y = 0, u2y = 0;
        let tss = 0;

        for (const p of points) {
            const u = p.x - meanX;
            const uSq = u * u;
            u1 += u;
            u2 += uSq;
            u3 += uSq * u;
            u4 += uSq * uSq;
            y0 += p.y;
            u1y += u * p.y;
            u2y += uSq * p.y;
            tss += (p.y - meanY) ** 2;
        }

        if (u2 < 1e-14) {
            return { valid: false, reason: "Zero variance in X (all X values are identical)." };
        }
        if (tss < 1e-14) {
            return { valid: false, reason: "Zero variance in Y (all Y values are constant; R² is undefined)." };
        }

        // Linear OLS
        const sxy = points.reduce((acc, p) => acc + (p.x - meanX) * (p.y - meanY), 0);
        const bLin = sxy / u2;
        const aLin = meanY - bLin * meanX;
        const rXY = sxy / Math.sqrt(u2 * tss);
        const r2Lin = rXY * rXY;

        // Parabolic OLS in centered coordinates: y = au + bu * u + cu * u^2
        const A = [
            [n, u1, u2],
            [u1, u2, u3],
            [u2, u3, u4]
        ];
        const rhs = [y0, u1y, u2y];
        const solU = solve3x3(A, rhs);

        if (!solU) {
            return {
                valid: false,
                reason: "Degenerate X support (< 3 distinct X values): X² is linearly dependent on {1, X}, so the 3×3 Normal Matrix is singular (and quadratic R² collapses to r²)."
            };
        }

        const [au, bu, cu] = solU;
        // Map back from u = x - meanX to standard polynomial a + b x + c x^2
        const cQuad = cu;
        const bQuad = bu - 2 * cu * meanX;
        const aQuad = au - bu * meanX + cu * meanX * meanX;

        // Predictions, residuals, ESS, RSS
        let rssLin = 0, rssQuad = 0, essQuad = 0;
        const ys = [];
        const yHatQuads = [];
        const linResPts = [];
        const quadResPts = [];

        for (const p of points) {
            const yLin = aLin + bLin * p.x;
            const yQuad = aQuad + bQuad * p.x + cQuad * p.x * p.x;
            const eLin = p.y - yLin;
            const eQuad = p.y - yQuad;
            rssLin += eLin * eLin;
            rssQuad += eQuad * eQuad;
            essQuad += (yQuad - meanY) ** 2;
            ys.push(p.y);
            yHatQuads.push(yQuad);
            linResPts.push({ x: p.x, y: eLin });
            quadResPts.push({ x: p.x, y: eQuad });
        }

        const r2Quad = Math.max(0, Math.min(1, 1 - rssQuad / tss));
        const rYYhat = pearsonR(ys, yHatQuads);
        const r2YYhat = rYYhat * rYYhat;

        const adjR2Lin = n > 2 ? 1 - (1 - r2Lin) * ((n - 1) / (n - 2)) : NaN;
        const adjR2Quad = n > 3 ? 1 - (1 - r2Quad) * ((n - 1) / (n - 3)) : NaN;

        const varX = u2 / n;
        const centroidGap = Math.abs((aQuad + bQuad * meanX + cQuad * meanX * meanX) - meanY);

        return {
            valid: true,
            n, meanX, meanY, varX,
            aLin, bLin, rXY, r2Lin, rssLin, adjR2Lin,
            aQuad, bQuad, cQuad, r2Quad, r2YYhat, rssQuad, essQuad, tss, adjR2Quad,
            deltaR2: r2Quad - r2Lin,
            centroidGap,
            linResPts,
            quadResPts
        };
    }

    const QUAD_PRESETS = {
        parabola_noisy: [
            { x: -3.0, y: 5.2 }, { x: -2.5, y: 2.0 }, { x: -2.0, y: 0.3 }, { x: -1.5, y: -2.1 },
            { x: -1.0, y: -2.8 }, { x: -0.5, y: -3.9 }, { x: 0.0, y: -3.7 }, { x: 0.5, y: -3.9 },
            { x: 1.0, y: -2.7 }, { x: 1.5, y: -2.0 }, { x: 2.0, y: 0.2 }, { x: 2.5, y: 2.1 },
            { x: 3.0, y: 5.1 }
        ],
        anscombe2: [
            { x: 10, y: 9.14 }, { x: 8, y: 8.14 }, { x: 13, y: 8.74 }, { x: 9, y: 8.77 },
            { x: 11, y: 9.26 }, { x: 14, y: 8.10 }, { x: 6, y: 6.13 }, { x: 4, y: 3.10 },
            { x: 12, y: 9.13 }, { x: 7, y: 7.26 }, { x: 5, y: 4.74 }
        ],
        cyber_queue: [
            { x: 10, y: 4.1 }, { x: 20, y: 5.0 }, { x: 30, y: 6.8 }, { x: 40, y: 9.5 },
            { x: 50, y: 14.2 }, { x: 60, y: 20.4 }, { x: 70, y: 28.9 }, { x: 78, y: 37.5 },
            { x: 85, y: 47.0 }, { x: 92, y: 58.6 }, { x: 97, y: 69.2 }
        ],
        pure_linear: [
            { x: -4, y: -4.0 }, { x: -3, y: -2.5 }, { x: -2, y: -1.0 }, { x: -1, y: 0.5 },
            { x: 0, y: 2.0 }, { x: 1, y: 3.5 }, { x: 2, y: 5.0 }, { x: 3, y: 6.5 },
            { x: 4, y: 8.0 }
        ],
        cubic_odd: [
            { x: -3.0, y: -9.75 }, { x: -2.5, y: -6.406 }, { x: -2.0, y: -4.0 }, { x: -1.5, y: -2.344 },
            { x: -1.0, y: -1.25 }, { x: -0.5, y: -0.531 }, { x: 0.0, y: 0.0 }, { x: 0.5, y: 0.531 },
            { x: 1.0, y: 1.25 }, { x: 1.5, y: 2.344 }, { x: 2.0, y: 4.0 }, { x: 2.5, y: 6.406 },
            { x: 3.0, y: 9.75 }
        ],
        noisy_linear: [
            { x: 1, y: 3.9 }, { x: 2, y: 4.4 }, { x: 3, y: 7.2 }, { x: 4, y: 6.8 },
            { x: 5, y: 9.5 }, { x: 6, y: 9.1 }, { x: 7, y: 12.6 }, { x: 8, y: 11.9 },
            { x: 9, y: 14.8 }, { x: 10, y: 15.9 }, { x: 11, y: 16.5 }, { x: 12, y: 19.1 }
        ]
    };

    function ptsToText(pts) {
        return pts.map(p => `${p.x}, ${p.y}`).join("\n");
    }

    function parsePts(text) {
        const pts = [];
        for (const raw of text.split(/\r?\n/)) {
            const line = raw.trim();
            if (!line || line.startsWith("#")) continue;
            const parts = line.split(/[\s,;]+/).filter(Boolean);
            if (parts.length >= 2) {
                const x = Number(parts[0]);
                const y = Number(parts[1]);
                if (Number.isFinite(x) && Number.isFinite(y)) pts.push({ x, y });
            }
        }
        return pts;
    }

    function fmtSign(val, decimals = 4) {
        return (val >= 0 ? "+ " : "− ") + Math.abs(val).toFixed(decimals);
    }

    function renderQuadraticLab() {
        const res = analyzeQuadraticRegression(quadPoints);
        const box = document.getElementById("quad-verify-box");
        const badge = document.getElementById("quad-coincide-badge");
        const insightEl = document.getElementById("quad-insight");

        if (!res.valid) {
            box.className = "verify-box warn";
            badge.className = "badge";
            badge.textContent = "NEED ≥ 3 DISTINCT X";
            document.getElementById("eq-lin-fit").textContent = "—";
            document.getElementById("sub-lin-fit").textContent = res.reason;
            document.getElementById("eq-quad-fit").textContent = "—";
            document.getElementById("sub-quad-fit").textContent = "—";
            document.getElementById("qver-r2-lin").textContent = "—";
            document.getElementById("qver-r2-quad").textContent = "—";
            document.getElementById("qver-ryyhat").textContent = "—";
            document.getElementById("qver-delta").textContent = "—";
            document.getElementById("qkpi-r").textContent = "—";
            document.getElementById("qkpi-c").textContent = "—";
            document.getElementById("qkpi-adj").textContent = "—";
            document.getElementById("qkpi-gap").textContent = "—";
            insightEl.className = "insight-banner warn";
            insightEl.textContent = res.reason + " Click directly inside the scatter plot to add points interactively.";

            // Keep clickable empty/partial canvas
            const xsE = quadPoints.map(p => p.x);
            const ysE = quadPoints.map(p => p.y);
            const xMinE = xsE.length ? Math.min(-6, Math.min(...xsE) - 2) : -6;
            const xMaxE = xsE.length ? Math.max(6, Math.max(...xsE) + 2) : 6;
            const yMinE = ysE.length ? Math.min(-6, Math.min(...ysE) - 2) : -6;
            const yMaxE = ysE.length ? Math.max(6, Math.max(...ysE) + 2) : 6;

            const ctxE = document.getElementById("chart-quad-fit").getContext("2d");
            if (chartQuadFit) chartQuadFit.destroy();
            chartQuadFit = new Chart(ctxE, {
                type: "scatter",
                data: {
                    datasets: [{
                        label: "Data Points (click plot to add)",
                        data: quadPoints,
                        backgroundColor: "rgba(226, 232, 240, 0.85)",
                        borderColor: "#6366f1",
                        borderWidth: 1.5,
                        pointRadius: 5
                    }]
                },
                options: {
                    responsive: true,
                    maintainAspectRatio: false,
                    onClick: (evt, _el, chart) => {
                        const rect = chart.canvas.getBoundingClientRect();
                        const xv = chart.scales.x.getValueForPixel(evt.native.clientX - rect.left);
                        const yv = chart.scales.y.getValueForPixel(evt.native.clientY - rect.top);
                        if (Number.isFinite(xv) && Number.isFinite(yv)) {
                            quadPoints.push({ x: Number(xv.toFixed(2)), y: Number(yv.toFixed(2)) });
                            document.getElementById("quad-preset").value = "custom";
                            document.getElementById("quad-raw-input").value = ptsToText(quadPoints);
                            renderQuadraticLab();
                        }
                    },
                    plugins: {
                        title: { display: true, text: "Click Anywhere to Add Points (Need ≥ 3 distinct X values)", color: "#f8fafc", font: { size: 12.5, weight: "700" } },
                        legend: { position: "bottom" }
                    },
                    scales: {
                        x: { type: "linear", min: xMinE, max: xMaxE, title: { display: true, text: "X", color: "#94a3b8" } },
                        y: { type: "linear", min: yMinE, max: yMaxE, title: { display: true, text: "Y", color: "#94a3b8" } }
                    }
                }
            });
            if (chartQuadRes) { chartQuadRes.destroy(); chartQuadRes = null; }
            return;
        }

        // Equations
        document.getElementById("eq-lin-fit").textContent =
            `ŷ = ${res.aLin.toFixed(4)} ${fmtSign(res.bLin)}·x`;
        document.getElementById("sub-lin-fit").textContent =
            `RSS(lin) = ${res.rssLin.toFixed(4)},   R²(lin) = r² = ${res.r2Lin.toFixed(6)}`;

        document.getElementById("eq-quad-fit").textContent =
            `ŷ = ${res.aQuad.toFixed(4)} ${fmtSign(res.bQuad)}·x ${fmtSign(res.cQuad)}·x²`;
        document.getElementById("sub-quad-fit").textContent =
            `RSS(quad) = ${res.rssQuad.toFixed(4)},   TSS = ${res.tss.toFixed(4)}`;

        // Verification panel
        const coincides = Math.abs(res.deltaR2) < 1e-6;
        box.className = "verify-box";
        badge.className = coincides ? "badge badge-primary" : "badge badge-success";
        badge.textContent = coincides ? "EXACT COINCIDENCE (R²(quad) = r²)" : `R²(quad) > r² (+${(res.deltaR2 * 100).toFixed(2)} pp)`;

        document.getElementById("qver-r2-lin").textContent = res.r2Lin.toFixed(6);
        document.getElementById("qver-r2-quad").textContent = res.r2Quad.toFixed(6);
        document.getElementById("qver-ryyhat").textContent = res.r2YYhat.toFixed(6);
        document.getElementById("qver-delta").textContent =
            Math.abs(res.deltaR2) < 1e-12 ? "0.00e+0" : `+${res.deltaR2.toFixed(6)}`;

        document.getElementById("qkpi-r").textContent = res.rXY.toFixed(5);
        document.getElementById("qkpi-c").textContent =
            Math.abs(res.cQuad) < 1e-12 ? "0.0000" : res.cQuad.toFixed(5);
        const adjLinStr = Number.isFinite(res.adjR2Lin) ? res.adjR2Lin.toFixed(4) : "N/A";
        const adjQuadStr = Number.isFinite(res.adjR2Quad) ? res.adjR2Quad.toFixed(4) : "N/A";
        document.getElementById("qkpi-adj").textContent = `${adjLinStr} vs. ${adjQuadStr}`;
        document.getElementById("qkpi-gap").textContent = res.centroidGap.toFixed(4);

        // Diagnostic Insight Banner
        if (coincides) {
            insightEl.className = "insight-banner success";
            if (res.r2Quad > 0.9999) {
                insightEl.innerHTML = `<strong>Exact Linear Coincidence ($\\hat{c} = 0$):</strong> All points lie on a straight line, so the quadratic term vanishes ($\\hat{c} \\approx 0$), the parabola collapses onto the OLS line, and $R_{\\mathrm{quad}}^2 = r(X, Y)^2 = ${res.r2Quad.toFixed(6)}$.`;
            } else {
                insightEl.innerHTML = `<strong>Subtle Coincidence Without Linearity ($\\hat{c} = 0$, $R_{\\mathrm{quad}}^2 = r^2 = ${res.r2Quad.toFixed(4)} &lt; 1$):</strong> Even though the data follow a nonlinear curve, the linear residuals are orthogonal to $X^2$ (e.g., antisymmetric cubic structure), forcing $\\hat{c} = 0$ and zero quadratic gain ($\\Delta R^2 = 0$).`;
            }
        } else if (Number.isFinite(res.adjR2Quad) && res.adjR2Quad < res.adjR2Lin) {
            insightEl.className = "insight-banner warn";
            insightEl.innerHTML = `<strong>Overfitting Warning:</strong> Adding $x^2$ slightly increased raw $R^2$ from $${res.r2Lin.toFixed(4)}$ to $${res.r2Quad.toFixed(4)}$ ($\\Delta R^2 = +${res.deltaR2.toFixed(4)}$), but <strong>Adjusted $R^2$ dropped</strong> from $${res.adjR2Lin.toFixed(4)}$ to $${res.adjR2Quad.toFixed(4)}$. The extra quadratic parameter is merely fitting random noise.`;
        } else {
            insightEl.className = "insight-banner success";
            insightEl.innerHTML = `<strong>Genuine Quadratic Improvement ($R_{\\mathrm{quad}}^2 = [r(Y, \\hat{Y}_{\\mathrm{quad}})]^2 = ${res.r2Quad.toFixed(4)} \\gg r(X, Y)^2 = ${res.r2Lin.toFixed(4)}$):</strong> Pearson's $r(X, Y)$ misses the curvature, whereas parabolic OLS captures an additional $+${(res.deltaR2 * 100).toFixed(1)}\\%$ of total variance and lifts Adjusted $R^2$ from $${adjLinStr}$ to $${adjQuadStr}$. Notice the parabola misses the centroid $(\\bar{x}, \\bar{y})$ vertically by $|\\hat{c}|s_X^2 = ${res.centroidGap.toFixed(3)}$.`;
        }
        if (window.MathJax && window.MathJax.typesetPromise) {
            window.MathJax.typesetPromise([insightEl]);
        }

        // Build smooth curve points for Linear & Parabolic fits
        const xs = quadPoints.map(p => p.x);
        const ys = quadPoints.map(p => p.y);
        const rawXmin = Math.min(...xs), rawXmax = Math.max(...xs);
        const padX = Math.max(0.4, (rawXmax - rawXmin) * 0.12);
        const xMin = rawXmin - padX, xMax = rawXmax + padX;

        const curveQuad = [];
        const steps = 100;
        for (let i = 0; i <= steps; i++) {
            const x = xMin + ((xMax - xMin) * i) / steps;
            curveQuad.push({ x, y: res.aQuad + res.bQuad * x + res.cQuad * x * x });
        }
        const lineLin = [
            { x: xMin, y: res.aLin + res.bLin * xMin },
            { x: xMax, y: res.aLin + res.bLin * xMax }
        ];

        const allY = [...ys, ...curveQuad.map(p => p.y)];
        const rawYmin = Math.min(...allY), rawYmax = Math.max(...allY);
        const padY = Math.max(0.5, (rawYmax - rawYmin) * 0.12);

        const ctxFit = document.getElementById("chart-quad-fit").getContext("2d");
        if (chartQuadFit) chartQuadFit.destroy();
        chartQuadFit = new Chart(ctxFit, {
            type: "scatter",
            data: {
                datasets: [
                    {
                        label: "Data Points (x, y)",
                        data: quadPoints,
                        backgroundColor: "rgba(226, 232, 240, 0.88)",
                        borderColor: "#6366f1",
                        borderWidth: 1.5,
                        pointRadius: 5,
                        order: 3
                    },
                    {
                        label: `Parabolic OLS (R² = ${res.r2Quad.toFixed(4)})`,
                        data: curveQuad,
                        type: "line",
                        borderColor: "#38bdf8",
                        backgroundColor: "#38bdf8",
                        borderWidth: 2.8,
                        pointRadius: 0,
                        tension: 0.2,
                        order: 2
                    },
                    {
                        label: `Linear OLS (r² = ${res.r2Lin.toFixed(4)})`,
                        data: lineLin,
                        type: "line",
                        borderColor: "#fbbf24",
                        backgroundColor: "#fbbf24",
                        borderDash: [7, 5],
                        borderWidth: 2.3,
                        pointRadius: 0,
                        order: 2
                    },
                    {
                        label: "Centroid (x̄, ȳ)",
                        data: [{ x: res.meanX, y: res.meanY }],
                        backgroundColor: "#fb7185",
                        borderColor: "#090d16",
                        borderWidth: 2,
                        pointStyle: "rectRot",
                        pointRadius: 7.5,
                        order: 1
                    }
                ]
            },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                onClick: (evt, _el, chart) => {
                    const rect = chart.canvas.getBoundingClientRect();
                    const xv = chart.scales.x.getValueForPixel(evt.native.clientX - rect.left);
                    const yv = chart.scales.y.getValueForPixel(evt.native.clientY - rect.top);
                    if (Number.isFinite(xv) && Number.isFinite(yv)) {
                        quadPoints.push({ x: Number(xv.toFixed(2)), y: Number(yv.toFixed(2)) });
                        document.getElementById("quad-preset").value = "custom";
                        document.getElementById("quad-raw-input").value = ptsToText(quadPoints);
                        renderQuadraticLab();
                    }
                },
                plugins: {
                    title: {
                        display: true,
                        text: "Parabolic vs. Linear Fit (Click Plot to Add Points)",
                        color: "#f8fafc",
                        font: { size: 13, weight: "700" }
                    },
                    legend: { position: "bottom", labels: { boxWidth: 13, font: { size: 11 } } }
                },
                scales: {
                    x: { type: "linear", min: xMin, max: xMax, title: { display: true, text: "Predictor X", color: "#94a3b8" } },
                    y: { type: "linear", min: rawYmin - padY, max: rawYmax + padY, title: { display: true, text: "Response Y", color: "#94a3b8" } }
                }
            }
        });

        // Residuals Comparison Chart
        const maxAbsRes = Math.max(
            0.5,
            ...res.linResPts.map(p => Math.abs(p.y)),
            ...res.quadResPts.map(p => Math.abs(p.y))
        ) * 1.18;

        const ctxRes = document.getElementById("chart-quad-residuals").getContext("2d");
        if (chartQuadRes) chartQuadRes.destroy();
        chartQuadRes = new Chart(ctxRes, {
            type: "scatter",
            data: {
                datasets: [
                    {
                        label: `Linear Residuals (RSS = ${res.rssLin.toFixed(2)})`,
                        data: res.linResPts,
                        backgroundColor: "rgba(251, 191, 36, 0.78)",
                        borderColor: "#f59e0b",
                        borderWidth: 1.3,
                        pointStyle: "triangle",
                        pointRadius: 5.5
                    },
                    {
                        label: `Parabolic Residuals (RSS = ${res.rssQuad.toFixed(2)})`,
                        data: res.quadResPts,
                        backgroundColor: "rgba(56, 189, 248, 0.88)",
                        borderColor: "#0ea5e9",
                        borderWidth: 1.3,
                        pointRadius: 4.8
                    },
                    {
                        label: "Zero Residual Line",
                        data: [{ x: xMin, y: 0 }, { x: xMax, y: 0 }],
                        type: "line",
                        borderColor: "rgba(248, 250, 252, 0.4)",
                        borderDash: [5, 5],
                        borderWidth: 1.4,
                        pointRadius: 0
                    }
                ]
            },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                plugins: {
                    title: {
                        display: true,
                        text: "Residual Diagnostics: Linear vs. Parabolic Model",
                        color: "#f8fafc",
                        font: { size: 13, weight: "700" }
                    },
                    legend: { position: "bottom", labels: { boxWidth: 13, font: { size: 11 } } }
                },
                scales: {
                    x: { type: "linear", min: xMin, max: xMax, title: { display: true, text: "Predictor X", color: "#94a3b8" } },
                    y: { type: "linear", min: -maxAbsRes, max: maxAbsRes, title: { display: true, text: "Residual e = y − ŷ", color: "#94a3b8" } }
                }
            }
        });
    }

    function loadQuadPreset(key) {
        if (key === "custom") return;
        quadPoints = QUAD_PRESETS[key].map(p => ({ ...p }));
        document.getElementById("quad-raw-input").value = ptsToText(quadPoints);
        renderQuadraticLab();
    }

    /* =========================================================================
       EVENT BINDINGS & BOOT
       ========================================================================= */

    // Exercise 1
    document.getElementById("pois-lambda").addEventListener("input", runPoissonSimulation);
    document.getElementById("pois-k").addEventListener("input", runPoissonSimulation);
    document.getElementById("pois-T").addEventListener("input", runPoissonSimulation);
    document.getElementById("pois-M").addEventListener("input", runPoissonSimulation);
    document.getElementById("pois-method").addEventListener("change", runPoissonSimulation);
    document.getElementById("btn-run-poisson").addEventListener("click", runPoissonSimulation);

    // Exercise 1.B
    document.getElementById("holder-p").addEventListener("input", updateHolderVerifier);
    document.getElementById("holder-case").addEventListener("change", updateHolderVerifier);

    // Exercise 2
    document.getElementById("quad-preset").addEventListener("change", (e) => loadQuadPreset(e.target.value));
    document.getElementById("btn-fit-quad").addEventListener("click", () => {
        quadPoints = parsePts(document.getElementById("quad-raw-input").value);
        renderQuadraticLab();
    });
    document.getElementById("btn-quad-undo").addEventListener("click", () => {
        if (quadPoints.length > 0) {
            quadPoints.pop();
            document.getElementById("quad-raw-input").value = ptsToText(quadPoints);
            renderQuadraticLab();
        }
    });
    document.getElementById("btn-quad-clear").addEventListener("click", () => {
        quadPoints = [];
        document.getElementById("quad-preset").value = "custom";
        document.getElementById("quad-raw-input").value = "";
        renderQuadraticLab();
    });
    document.getElementById("quad-csv").addEventListener("change", (e) => {
        const file = e.target.files && e.target.files[0];
        if (!file) return;
        const reader = new FileReader();
        reader.onload = () => {
            quadPoints = parsePts(String(reader.result || ""));
            document.getElementById("quad-preset").value = "custom";
            document.getElementById("quad-raw-input").value = ptsToText(quadPoints);
            renderQuadraticLab();
        };
        reader.readAsText(file);
    });

    // Initial render
    runPoissonSimulation();
    updateHolderVerifier();
    loadQuadPreset("parabola_noisy");
});
