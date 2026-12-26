# PC-14128. Fraction of network-formed Abelian-Higgs string loops that evolve like long-lived Nambu-Goto loops

Injection–recovery test for rare quadratic-lived loops. Simulate 100 or 1000 loops with log-uniform lengths from 100 to 10000 and four injected slow fractions. Detection requires survival beyond two length units under random censoring. The perfect-detection binomial limit is a reference. No new network loops or empirical bound are claimed.

Conditional experiments on loop populations and geometric diagnostics. The source function for each question is separate or explicitly selected by the numeric problem ID.

The four tasks each cover two control cases with 16384 realizations apiece. The indices a = case % 4 and b = case / 4 select parameters in the implementation. The generator seed is 1000003 × problem number + rep. These exploratory model tests use synthetic inputs. They do not establish observational agreement or replace the full open-problem requirements. Compare replicate means, uncertainty, sensitivity to controls and sample counts. A time guard can reduce the realized counts.

Compile with g++ -O3 -march=znver3 -std=c++17 -fopenmp solve.cpp -o solve. See run.sbatch for the production invocation. An extra final argument small exercises every control once at reduced cost.

