"""Run local, explicitly configured ancestry and mutation simulations using genuine msprime."""
import argparse
import csv
import json
import math
import platform
import sys
from pathlib import Path


VERSION = "1.3.4"
TSKIT_VERSION = "1.0.0"
MAX_SEED = 2**32 - 1
EVENTS = {
    "population_split": {"time", "derived", "ancestral"},
    "admixture": {"time", "derived", "ancestral", "proportions"},
    "population_parameters_change": {"time", "initial_size", "growth_rate", "population"},
    "mass_migration": {"time", "source", "dest", "proportion"},
    "migration_rate_change": {"time", "rate", "source", "dest"},
    "symmetric_migration_rate_change": {"time", "rate", "populations"},
    "instantaneous_bottleneck": {"time", "population", "strength"},
    "simple_bottleneck": {"time", "population", "proportion"},
}


def fields(value, allowed, required=()):
    if not isinstance(value, dict):
        raise ValueError("Expected a JSON object")
    unknown = value.keys() - set(allowed)
    missing = set(required) - value.keys()
    if unknown or missing:
        raise ValueError(f"Unrecognized fields {sorted(unknown)}; missing fields {sorted(missing)}")
    return value


def unique(items):
    obj = {}
    for name, value in items:
        if name in obj:
            raise ValueError("Duplicate JSON key: " + name)
        obj[name] = value
    return obj


def finite(value):
    if isinstance(value, dict):
        for item in value.values():
            finite(item)
    elif isinstance(value, list):
        for item in value:
            finite(item)
    elif isinstance(value, float) and not math.isfinite(value):
        raise ValueError("Numbers must be finite")


def integer(value, name, lower=1, upper=None):
    if type(value) is not int or value < lower or (upper is not None and value > upper):
        raise ValueError("Invalid " + name)
    return value


def boolean(value, name):
    if type(value) is not bool:
        raise ValueError(name + " must be true or false")
    return value


def rate_map(ms, value, length):
    if isinstance(value, dict):
        fields(value, {"position", "rate"}, {"position", "rate"})
        rate = ms.RateMap(position=value["position"], rate=value["rate"])
        if rate.sequence_length != length:
            raise ValueError("Rate-map endpoint must equal sequence_length")
        return rate
    if type(value) not in (int, float) or value < 0:
        raise ValueError("Expected a nonnegative scalar rate or a position/rate map")
    return value


def demography(ms, spec):
    dem = ms.Demography()
    for p in spec["populations"]:
        fields(p, {"name", "initial_size", "growth_rate", "description", "initially_active", "default_sampling_time"},
               {"name", "initial_size"})
        dem.add_population(**p)
    for migration in spec.get("migration_rates", []):
        fields(migration, {"source", "dest", "rate"}, {"source", "dest", "rate"})
        dem.set_migration_rate(**migration)
    previous = 0
    for event in spec.get("events", []):
        name = event.get("type")
        if name not in EVENTS:
            raise ValueError("Unsupported demographic event: " + str(name))
        args = {k: v for k, v in event.items() if k != "type"}
        fields(args, EVENTS[name], {"time"})
        if args["time"] < previous:
            raise ValueError("List events in increasing backward time; order is preserved for simultaneous events")
        previous = args["time"]
        getattr(dem, "add_" + name)(**args)
    return dem


def ancestry_models(ms, models):
    classes = {
        "hudson": (ms.StandardCoalescent, {"duration"}),
        "dtwf": (ms.DiscreteTimeWrightFisher, {"duration"}),
        "smc": (ms.SmcApproxCoalescent, {"duration"}),
        "smc_prime": (ms.SmcPrimeApproxCoalescent, {"duration"}),
        "sweep_genic_selection": (ms.SweepGenicSelection,
            {"duration", "position", "start_frequency", "end_frequency", "s", "dt"}),
    }
    if not models:
        raise ValueError("ancestry_models cannot be empty")
    chosen = []
    for model in models:
        name = model.get("type")
        if name not in classes:
            raise ValueError("Unsupported ancestry model: " + str(name))
        constructor, allowed = classes[name]
        args = {k: v for k, v in model.items() if k != "type"}
        chosen.append(constructor(**fields(args, allowed)))
    return chosen


def simulate(ms, tskit, numpy, spec, output):
    allowed = {"populations", "samples", "events", "migration_rates", "sequence_length", "recombination_rate",
               "ancestry_seed", "ancestry_models", "replicates", "mutations", "discrete_genome", "ploidy",
               "record_migrations", "write_vcf"}
    fields(spec, allowed, {"populations", "samples", "sequence_length", "recombination_rate", "ancestry_seed"})
    if not spec["samples"] or not spec["populations"]:
        raise ValueError("At least one population and sample set are required")
    length = spec["sequence_length"]
    if type(length) not in (int, float) or length <= 0:
        raise ValueError("sequence_length must be positive")
    dem = demography(ms, spec)
    samples = []
    for row in spec["samples"]:
        fields(row, {"num_samples", "population", "time", "ploidy"}, {"num_samples", "population"})
        integer(row["num_samples"], "num_samples")
        if "ploidy" in row:
            integer(row["ploidy"], "sample ploidy")
        samples.append(ms.SampleSet(**row))
    reps = integer(spec.get("replicates", 1), "replicates")
    ancestry_seed = integer(spec["ancestry_seed"], "ancestry_seed", upper=MAX_SEED)
    opts = dict(samples=samples, demography=dem, sequence_length=length, ploidy=integer(spec.get("ploidy", 2), "ploidy"),
                recombination_rate=rate_map(ms, spec["recombination_rate"], length),
                discrete_genome=boolean(spec.get("discrete_genome", True), "discrete_genome"),
                record_migrations=boolean(spec.get("record_migrations", False), "record_migrations"),
                random_seed=ancestry_seed, num_replicates=reps)
    if "ancestry_models" in spec:
        opts["model"] = ancestry_models(ms, spec["ancestry_models"])
    overlay = "mutations" in spec
    mut = spec.get("mutations", {})
    if overlay:
        fields(mut, {"rate", "seed", "model", "discrete_genome"}, {"rate", "seed"})
        mseed = integer(mut["seed"], "mutation seed", upper=MAX_SEED)
        modes = {"JC69": ms.JC69, "binary": ms.BinaryMutationModel, "infinite_alleles": ms.InfiniteAlleles}
        model_name = mut.get("model", "JC69")
        if model_name not in modes:
            raise ValueError("Mutation model must be JC69, binary or infinite_alleles")
        mutation_class = modes[model_name]
        mut_opts = dict(rate=rate_map(ms, mut["rate"], length),
                        discrete_genome=boolean(mut.get("discrete_genome", True), "mutation discrete_genome"))
    vcf = boolean(spec.get("write_vcf", False), "write_vcf")
    if vcf and not (overlay and mut_opts["discrete_genome"] and int(length) == length):
        raise ValueError("write_vcf requires a discrete-genome mutation overlay for 1-based variant coordinates")
    run = {"msprime": ms.__version__, "tskit": tskit.__version__, "numpy": numpy.__version__, "python": platform.python_version(),
           "ancestry_seed": ancestry_seed, "replicates": reps, "ancestry_model": spec.get("ancestry_models", [{"type":"hudson"}]),
           "discrete_genome": opts["discrete_genome"], "mutation_overlay": overlay,
           "mutation_seed_rule": "((seed - 1 + zero_based_replicate) % 4294967295) + 1" if overlay else None,
           "time_units": "generations", "coordinate_units": "bases", "total_sites": 0, "zero_site_replicates": 0}
    with (output / "replicates.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["replicate", "tree_sequence", "sequence_length", "samples", "individuals", "populations", "trees",
                         "nodes", "edges", "sites", "mutations", "mutation_seed"])
        for i, ts in enumerate(ms.sim_ancestry(**opts)):
            seed = ((mseed - 1 + i) % MAX_SEED) + 1 if overlay else None
            if overlay:
                ts = ms.sim_mutations(ts, random_seed=seed, model=mutation_class(), **mut_opts)
            stem = "replicate-" + str(i + 1).zfill(6)
            ts.dump(output / (stem + ".trees"))
            if vcf:
                with (output / (stem + ".vcf")).open("w", encoding="utf-8", newline="") as out:
                    # tskit transforms both site positions and the contig endpoint internally.
                    ts.write_vcf(out, position_transform=lambda x: numpy.minimum(numpy.asarray(x, dtype=numpy.int64) + 1, int(length)))
            writer.writerow([i+1, stem+".trees", ts.sequence_length, ts.num_samples, ts.num_individuals, ts.num_populations,
                             ts.num_trees, ts.num_nodes, ts.num_edges, ts.num_sites, ts.num_mutations, seed])
            run["total_sites"] += ts.num_sites
            run["zero_site_replicates"] += ts.num_sites == 0
    if overlay and run["zero_site_replicates"]:
        print(f"WARNING. {run['zero_site_replicates']} of {reps} replicates have zero mutated sites. The genealogies are valid; inspect the mutation rate, region length and seed for variant analyses.")
    (output / "runtime.json").write_text(json.dumps(run, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("version"); p.add_argument("model", type=Path); p.add_argument("output", type=Path)
    args = p.parse_args()
    try:
        import msprime
        import tskit
        import numpy
    except (ImportError, OSError) as exc:
        print("Missing scientific runtime: "+str(exc)+". Install msprime=="+VERSION+" and tskit=="+TSKIT_VERSION+" in the selected Python environment.")
        return 3
    if (msprime.__version__, tskit.__version__) != (args.version, TSKIT_VERSION):
        print(f"Found msprime {msprime.__version__} and tskit {tskit.__version__}. Select a Python environment with msprime {args.version} and tskit {TSKIT_VERSION}.")
        return 3
    try:
        spec = json.loads(args.model.read_text(encoding="utf-8-sig"), object_pairs_hook=unique)
        finite(spec)
        simulate(msprime, tskit, numpy, spec, args.output)
    except Exception as exc:
        print(type(exc).__name__ + ": " + str(exc))
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
