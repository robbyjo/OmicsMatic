# Tangram 1.0.3 qualification

The packaged original mapper reproduced every tested weight, annotation score and projected expression value from independently invoked Tangram 1.0.3. Both routes used CPU PyTorch 1.13.1, a single execution thread and seed 42. The released wheel's mapping, optimizer, projection and test sources match Broad's pinned source commit. [Source and license verification](SOURCE.json) · [Packaged runtime and controls](ORIGINAL-VS-PACKAGED.json)

| Comparison | Reference cells | Locations | Mapping weights | Annotation scores | Projected expression values |
| --- | ---: | ---: | ---: | ---: | ---: |
| Complete Broad cluster benchmark, 500 epochs | 26,431 | 9,852 | 177,336 | 177,336 | 2,453,148 |
| Cell-mode test on evenly sampled benchmark observations, 50 epochs | 96 | 80 | 7,680 | 1,200 | 4,000 |
| Cluster-mode marker-ranking test, 50 epochs | 87 | 80 | 720 | 720 | — |

The complete control mapped 18 reference subclasses and projected 249 genes. The original test's first expected map probability was 0.0023217443; the measured value was 0.0023217318. The authors compare at three decimal places. The gene-expression cosine score averaged 0.32459110 and the final training score was 0.32458952, satisfying the released three-decimal criterion. The authors’ separate gene-score table returned area under the curve 0.7505978294648785, matching the recorded expectation of 0.750597829464878. [Released tests](https://github.com/broadinstitute/Tangram/blob/5026048e8d057f1f54ec26fa9115c693a4caf09d/tests/tangram_test.py)

The cell-mode test trained on 25 genes and excluded the other 25 from the optimizer. All 2,000 excluded gene predictions matched the original program. The comparison measures agreement between implementations. Assessing prediction accuracy would require independent observed expression. Reproducing the mouse ageing study would also require its reference selections, held-out panels and TISSUE tests. The separate marker-ranking check follows the three facial notebooks' Scanpy procedure on benchmark data, using three markers per represented group. Nine sufficiently represented groups yielded 20 distinct shared training genes. [Cell-mode comparison](ORIGINAL-VS-PACKAGED.json) · [Ranked-marker comparison](RANK-PACKAGED.json)

The independent Java annotation projector also returned all 177,336 original cluster-mode scores and all 1,024 scores from a constrained reference control. In the constrained case, release 1.0.3 applied every mapped row to the final projection across the tested thresholds. [Original cluster comparison](NATIVE-CLUSTER.json) · [Constrained control](NATIVE-CONSTRAINED.json)

## Repeat the public controls

Restore all three original benchmark files to a private `public` subdirectory using the generation-pinned commands in the reference receipt. Place the tested jar in that work directory as `tangram.jar`, copy the verification scripts there, and select the Tangram Python runtime. [Public source generations and checksums](CONTROL-REFERENCE-GCS.json) · [Tested JAR and targeted Java tests](JAVA-QUALIFICATION.json)

```bash
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=42
export TANGRAM_PYTHON="$HOME/.local/opt/omicsmatic/tangram/1.0.3/bin/python"
"$TANGRAM_PYTHON" -B original_control.py "$PWD"
"$TANGRAM_PYTHON" -B cell_control.py "$PWD"
bash run_controls.sh "$PWD"
"$TANGRAM_PYTHON" -B rank_control.py "$PWD"
java -jar tangram.jar tangram --reference rank-control/reference.h5ad --spatial cell-control/spatial.h5ad \
  --mode clusters --annotation subclass_label --rank-markers 3 --epochs 50 --seed 42 --out packaged-ranked
"$TANGRAM_PYTHON" -B rank_control.py "$PWD" --out RANK-PACKAGED.json
```

The final JAR was also run with a CUDA device request against the CPU-only runtime. It exited 3, published a warning identifying the unavailable device, suggested `--device cpu`, and produced no scientific result directory.
