"""Compare the Java table and FASTA operations against outputs produced by original dRep."""

from original_compare import CASES, run, table


def indexed(path, key="genome"):
    _, records = table(path)
    result = {row[key]: row for row in records}
    assert len(result) == len(records)
    return result


def score_difference(expected, observed):
    assert expected.keys() == observed.keys()
    delta = max(abs(float(row["score"]) - float(observed[g]["score"])) for g, row in expected.items())
    assert delta < 1.e-10
    return delta


def compare_native(a, env):
    base = ["java", "-jar", a.jar, "drep"]
    records = {}
    def execute(name, op, arguments):
        out = a.out / ("native-" + name)
        run([*base, op, *arguments, "--out", out], out.with_suffix(".log"), env)
        return out

    full = a.direct / "dereplicate-animf/data_tables"
    original_info = indexed(full / "genomeInformation.csv")
    result = execute("genome-info", "genome-info", ["--genomes", a.inputs / "genomes.list"])
    computed = indexed(result / "genomeInformation.csv")
    assert computed.keys() == original_info.keys()
    for name in computed:
        for key in ("length", "N50"):
            assert int(float(computed[name][key])) == int(float(original_info[name][key]))
    records["genome_info"] = dict(assemblies=len(computed), fields=["length", "N50"], exact=True)
    out = execute("quality-filter", "filter", ["--genome-info", full / "genomeInformation.csv",
                                               "--completeness", "98", "--contamination", "1"])
    filtered = indexed(out / "genomeInformation.csv")
    direct_pass = indexed(a.direct / "filter-animf/data_tables/Bdb.csv")
    assert filtered.keys() == direct_pass.keys()
    records["filter"] = dict(original_input=len(original_info), kept=sorted(filtered), exact=True)
    records["primary_clusters"] = {}
    records["secondary_clusters"] = {}
    records["choose"] = {}
    for case, (op, algorithm, quality) in CASES.items():
        direct = a.direct / case / "data_tables"
        expected = indexed(direct / "Cdb.csv")
        primary = execute(case + "-primary", "primary-clusters",
                          ["--pairs", direct / "Mdb.csv", "--primary-ani", "0.90", "--linkage", "average"])
        observed = indexed(primary / "Cdb.csv")
        assert observed.keys() == expected.keys()
        assert all(observed[g]["primary_cluster"] == expected[g]["primary_cluster"] for g in expected)
        records["primary_clusters"][case] = dict(genomes=len(expected), exact_original_cluster_labels=True,
                                                  mash_rows=len(table(direct / "Mdb.csv")[1]))
        out = execute(case + "-clusters", "secondary-clusters",
                      ["--pairs", direct / "Ndb.csv", "--secondary-ani", "0.95",
                       "--minimum-coverage", "0.4", "--algorithm", algorithm])
        actual = indexed(out / "Cdb.csv")
        assert expected.keys() == actual.keys()
        for name in actual:
            assert all(actual[name][k] == expected[name][k] for k in ("primary_cluster", "secondary_cluster"))
        records["secondary_clusters"][case] = dict(genomes=len(expected), exact_original_cluster_labels=True)
        if op == "compare":
            continue
        arguments = ["--clusters", direct / "Cdb.csv", "--genome-info", direct / "genomeInformation.csv"]
        if quality == "ignore":
            arguments += ["--ignore-genome-quality", "true"]
        out = execute(case + "-choose", "choose", arguments)
        left, right = indexed(direct / "Sdb.csv"), indexed(out / "Sdb.csv")
        e = score_difference(left, right)
        lw, rw = indexed(direct / "Wdb.csv"), indexed(out / "Wdb.csv")
        w = score_difference(lw, rw)
        assert all(lw[gen]["cluster"] == rw[gen]["cluster"] for gen in lw)
        records["choose"][case] = dict(assemblies=len(left), winners=sorted(lw), scores_compared=len(left) + len(lw),
                                       maximum_absolute_score_error=max(e, w))
    return records
