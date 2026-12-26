# PC-14759. Existence of remanent magnetization from an ancient internal core dynamo at asteroid (16) Psyche

Sum dipole moments of cells in a shell from 0.5 to 1 Psyche radius. Compare two coherence lengths with random, spin-aligned, intact dipole-imprinted or tilted coherent magnetization. Cells acquire a bias only if their prescribed depth-dependent cooling time is shorter than a sampled duration. Compare the SI moment with 2e14 A m², absolute tilt cosine and fractional residual field power outside the centered dipole on a sphere of radius 1.5. This is a detectability test with arbitrary remanence priors. It omits present-day solar wind and induction.

Each realization draws new forcing or population parameters. Compare matched seeds between controls. Measurements are synthetic forward-model diagnostics.

The four tasks each cover two control cases with 2048 realizations apiece. The indices a = case % 4 and b = case / 4 select parameters in the implementation. The generator seed is 1000003 × problem number + rep. These exploratory model tests use synthetic inputs. They do not establish observational agreement or replace the full open-problem requirements. Compare replicate means, uncertainty, sensitivity to controls and sample counts. A time guard can reduce the realized counts.

Compile with g++ -O3 -march=znver3 -std=c++17 -fopenmp solve.cpp -o solve. See run.sbatch for the production invocation. An extra final argument small exercises every control once at reduced cost.

