# fix the error in parallel2 scenario

#### try copilot: NAH, made it worse. didnt give more print info

#### replace src/OutputWriters with original, given scripts (maybe we changed sth in these given OutputWriterParaview\.cpp scripts, etc): NAH, very unlikely to be the cause

### try reproducing error locally (what input params tho?)

`rm -rf build`

`mkdir -p build && cd build`

`cmake -DCMAKE_BUILD_TYPE=Debug -DPROFILE=ON -DNUMSIM_FAST_MATH=OFF ..`

`make install`

`mpirun -n 2 ./numsim_parallel ../test/0_driven_cavity/input_parameters.txt`

\=============================

default params, n=2: runs, results look plausible in paraview

default params, n=4: runs, results look plausible in paraview

default params, n=3: **FAILS**

* prinzipiell sollte es möglich sein, MPI mit n = 3 laufen zu lassen, aber unser Code handelt es nicht.

non-square grids (30x20), n=4: runs, results look plausible in paraview

non-square physical size (3.0 x 2.0), n=4: runs, results look plausible in paraview

larger (square) grids (30x30), n=4: runs, results look plausible in paraview

small physicalSizes(0.1 x 0.1), n=4:runs, results look plausible in paraview

small odd cellCount(5x5), n=4: **FAILS**

odd cellCount(21 x 21), n=4: **FAILS**

odd cellCount(21 x 21), n=3: runs

small even cellCount(4x4), n=4: runs (but gives 5x5 image??)

10x20 cells, n=2: runs

**TODO: in cluster scenario 3: nodes, 100x200 cells, 2 notes (each node has 30+ processes)**&#x20;

ERRORS might be:

* really big physicalSizes
* really big cellCount

[i think nothing else is varied in the tests](https://numsim-exercises.readthedocs.io/en/latest/exercise2/hints.html#scenarios)

### later

improve runtimes/accuracies if needed

[examine runtime scaling with num of processes, etc](https://numsim-exercises.readthedocs.io/en/latest/exercise2/submission.html#questions-for-the-interview-abnahme)(abnahmefragen)

commenting code

## [Submit](https://opendihu-ci.informatik.uni-stuttgart.de/numsim/)

• in outer CMakeLists remove line "add\_subdirectory(test)"

• zip the src/ folder and outermost CMakeLists.txt. upload zip

## Für Abnahme Vorbereiten

TODO
