# ForceAtlas2 embedding of a human single-cell neighbor graph

[R021, Methods, Trajectory analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) used Scanpy to construct a neighbor graph in diffusion space and initialized the layout with the first two principal components. The Java command starts with that weighted graph and those two coordinates per cell. Diffusion-space construction, principal-graph fitting, gene tests and pseudotime assignment are separate analyses.

## Run

```sh
java -jar omicsmatic.jar forceatlas2 embed --cells pcs.tsv --edges graph.tsv --out new-layout
```

The command needs no Python installation. Both inputs are tab-separated with headers. Use unique cell IDs and retain the intended cell order. Initial coordinates must be finite. For example, `pcs.tsv` could contain these rows.

```tsv
cell	pc1	pc2
A	-1	0
B	0	1
C	1	0
D	0	-1
```

Use finite, positive connectivity weights in `graph.tsv`. Include each undirected pair once. Omit the zero diagonal and absent edges. The Java reader orders edges by the upper triangle of the adjacency matrix in cell order.

```tsv
source	target	weight
A	B	0.8
B	C	0.6
C	D	0.9
D	A	0.5
```

To export an existing Scanpy analysis, use the exact prepared neighbor graph and PC scores. The following example assumes those arrays are already aligned in `adata`. Check the keys for the analysis in question. The code refuses an asymmetric graph.

```python
import numpy as np
import pandas as pd
from scipy.sparse import triu

ids = adata.obs_names.to_numpy()
pcs = np.asarray(adata.obsm["X_pca"])[:, :2]
g = adata.obsp["connectivities"].tocsr()
if (g != g.T).nnz or np.any(g.diagonal() != 0):
    raise ValueError("Check graph symmetry and the diagonal before exporting")
upper = triu(g, k=1, format="coo")
upper.eliminate_zeros()
pd.DataFrame(dict(cell=ids, pc1=pcs[:, 0], pc2=pcs[:, 1])).to_csv(
    "pcs.tsv", sep="\t", index=False)
pd.DataFrame(dict(source=ids[upper.row], target=ids[upper.col], weight=upper.data)).to_csv(
    "graph.tsv", sep="\t", index=False)
```

`embedding.tsv` gives `cell`, `FA1` and `FA2` in the original order. Treat these as display coordinates. Their direction and distance do not measure elapsed time. Isolated cells receive gravity and repulsion alone and produce a warning.

**If the command stops**, check `WARNINGS.md` and `analysis-status.json`. SKIP3 means a required file is missing. Restore it before retrying. For FAIL2, check IDs, repeated pairs, weights, PC scale and the positive iteration count. A layout with zero traction or nonfinite dynamics stops without publishing coordinates. Use a new output directory on retry.

## Numerical reference

The article gives no exact ForceAtlas2 version or iteration count. This command uses the [Scanpy 1.9.3 layout settings](https://github.com/scverse/scanpy/blob/1.9.3/scanpy/tools/_draw_graph.py) and [fa2 0.3.5](https://pypi.org/project/fa2/0.3.5/) as explicit comparison choices. The default is 500 iterations. Set `--iterations` to change it. The solver uses a Barnes–Hut opening parameter of 1.2, repulsion scaling of 2, gravity and jitter tolerance of 1, and linear edge weights. Node mass is one plus degree. The tree traverses each cell in turn. It updates both endpoints for each direct leaf visit, as in the Python release, and only the current cell for an aggregate region. Other variants can differ.

The [verifier](forceatlas2/verify.py) checks the source archive SHA-256 before loading the unmodified Python files. Use Python 3.11 or newer with NumPy, SciPy and tqdm. The comparison used Python 3.14, NumPy 2.5.5, SciPy 1.18.1 and tqdm 4.70.2.

```sh
curl -fLO https://files.pythonhosted.org/packages/48/d1/aa67d917628d29b83f3413790155da575865f3eab8b6e577c5871ef987d8/fa2-0.3.5.tar.gz
python -I -B docs/literature/forceatlas2/verify.py --java java --jar omicsmatic.jar --source fa2-0.3.5.tar.gz --work fresh-check --receipt comparison.json
```

Every coordinate matched the uncompiled Python reference on a synthetic weighted graph of 24 cells after 1, 25 and 500 iterations and on 15 cells with coincident starting positions and an isolated cell after 15 iterations. The test compares raw coordinates directly with an absolute tolerance below 10⁻⁹. A separate Java preview checked five iterations on 50,000 synthetic cells with 200,000 edges and a 192 MiB heap. The study's exact graph, PC scores and biological trajectory were not reproduced.
