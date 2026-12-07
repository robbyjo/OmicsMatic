# ADMIXTOOLS

Use the original programs to calculate D and f4 with qpDstat, f3 with qp3Pop, mixture coefficients with qpAdm, population rank tests with qpWave, and graph fits with qpGraph. The CLI accepts the 12 June 2017 source revision and releases 5.1 and 7.0.1. The adapter retains original output and a normalized table with the original population order. [Command and runtime guide](ADAPTER.md)

Independent checks cover all five programs on each of the three original releases. They also compare real published population results in four papers. [Original benchmark](ORIGINAL.md) · [Reviewed paper uses](PAPERS.md) · [Ranis](RANIS.md) · [Shimao](SHIMAO.md) · [Australian published figure](P041-PUBLISHED-FIGURE.json) · [Armenian workbooks and genotypes](P180.md)

Record the program version, group order, marker selection, outgroup membership and jackknife settings. Sparse quartets can produce printed zeroes even when no positions support the estimate. The adapter identifies these rows and distinguishes an entirely unsupported job. [Source-checked diagnostics](ADAPTER-DIAGNOSTICS.json)
