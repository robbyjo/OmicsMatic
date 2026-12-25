/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R046. Fit prepared signed networks, upstream of corneto graph --profile seeds. */
final class CausalFitCli {
    private CausalFitCli() {}

    private static final String HELP = """
            causal-fit prepare --profile r046 --network ppis.csv [--activities acts_df.csv] --out NEW
            causal-fit prepare --profile network --network PKN.tsv --inputs IN.tsv --outputs OUT.tsv --out NEW
              Optionally supply --weights W.tsv or --expression genes-by-cells.mtx --genes genes.tsv
              --cells cells.tsv [--target Monocyte]. No solver runs during preparation.
              Use network.tsv (full ordered prior) with the surviving inputs.tsv and outputs.tsv for fitting.
              See measurements.tsv, retained.tsv and WARNINGS.md for omitted nodes and paths.
            causal-fit layers --fits fits.tsv --out NEW
              Java only. Supply the full, ordered export for seeds 0 to 99 with artificial links.
              signal-layers.tsv gives per-seed node layers for selected signals. Cycles fail.
              No private flow, objective or optimality checks on exported rows alone.
            causal-fit run --network PKN.tsv --inputs IN.tsv --outputs OUT.tsv --weights W.tsv
              --solver scipy|gurobi --python PYTHON_EXE --out NEW [--timeout 3600]
              PKN: source, mor (+1/-1), target. Inputs and outputs: node, score.
              Check objective-checks.tsv for all four objective terms and flows without signals.
              Check signal-checks.tsv for the replayed edge perturbation and selected signal count.
              Weights: node, weight (0..1). Supply tab-separated files with headers.
              Fits all 100 seeds with LIANA+ and CORNETO. See docs/literature/causal-fit.md.
              scipy uses HiGHS. gurobi requires your own licensed installation and
              GRB_LICENSE_FILE pointing to your private file. Never pass a license on the CLI.
              SKIP3 restore files, runtime or license. FAIL2 check inputs and solver.
              Solver choice is explicit. No automatic installation or fallback.""";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println(HELP);
            return 0;
        }
        try {
            if (args[0].equals("prepare")) return CausalPrior.run(args, out, err);
            if (args[0].equals("layers")) return CausalLayers.run(args, out, err);
            if (!args[0].equals("run")) throw new IOException("Choose prepare, layers or run");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("network","inputs","outputs","weights","solver","python","timeout","out"));
            return VariantScoreAnalysis.execute("causal-fit", "run", opts, out, err,
                    (dir, manifest, warnings) -> fit(opts, dir, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check causal-fit --help.");
            return 2;
        }
    }

    static String node(String s) throws IOException {
        if (!s.matches("[A-Za-z0-9.+()/-][A-Za-z0-9_.+() /-]*") || !s.equals(s.strip())
                || Set.of("NA","N/A","NaN","None","NULL","n/a","nan","null","-NaN","-nan").contains(s))
            throw new IOException("Use plain node names without missing markers or reserved prefixes");
        return s;
    }

    private static void fit(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                            List<String> warnings) throws Exception {
        String solver = FollowupSupport.required(opts, "solver");
        if (!Set.of("scipy","gurobi").contains(solver)) throw new IOException("Specify scipy or gurobi");
        int timeout = positive(opts.getOrDefault("timeout", "3600"), "timeout");
        manifest.put("solver", solver);
        Path scratch = Files.createDirectory(dir.resolve("private"));
        var pins = new ArrayList<Pin>();
        var measured = new HashSet<String>();
        var edges = new LinkedHashMap<List<String>,Integer>();
        var inputs = new LinkedHashMap<String,Double>();
        var outputs = new LinkedHashMap<String,Double>();
        var weights = new LinkedHashMap<String,Double>();
        var nodes = new HashSet<String>();
        for (String name : List.of("network","inputs","outputs","weights")) {
            Pin file = input(opts, name);
            pins.add(file);
            manifest.put(name + "_sha256", file.sha256());
            boolean graph = name.equals("network"), weight = name.equals("weights");
            String key = weight ? "weight" : "score";
            String[] columns = graph ? new String[]{"source","mor","target"} : new String[]{"node",key};
            var seen = new HashSet<String>();
            try (var in = open(file.path(), columns);
                 var out = Files.newBufferedWriter(scratch.resolve(name))) {
                for (var row : in) {
                    if (graph) {
                        String a = node(field(row,"source")), b = node(field(row,"target"));
                        double mor = number(field(row,"mor"),"mor");
                        if (Math.abs(mor) != 1 || a.equals(b))
                            throw new IOException("Require unique non-self edges with mor +1 or -1");
                        Integer previous = edges.putIfAbsent(List.of(a,b),(int)mor);
                        if (previous != null) {
                            if (previous != (int)mor)
                                throw new IOException("Resolve conflicting signs for the same directed pair before fitting");
                            throw new IOException("Require unique non-self edges with mor +1 or -1");
                        }
                        nodes.add(a);
                        nodes.add(b);
                        out.write(a + "\t" + (int)mor + "\t" + b + "\n");
                    } else {
                        String n = node(field(row,"node"));
                        double x = number(field(row,key),key);
                        if (!seen.add(n)) throw new IOException("Duplicate node in " + name);
                        if (weight ? x < 0 || x > 1 : x == 0)
                            throw new IOException("Use weights in [0,1] and nonzero signed scores");
                        if (!weight && (!nodes.contains(n) || !measured.add(n)))
                            throw new IOException("Use disjoint input and output nodes present in the network");
                        (weight ? weights : name.equals("inputs") ? inputs : outputs).put(n,x);
                        out.write(n + "\t" + x + "\n");
                    }
                }
            }
            int size = graph ? edges.size() : seen.size();
            if (size == 0) throw new IOException("Supply at least one row in " + name);
            manifest.put(name + "_rows", size);
        }

        String exe = FollowupSupport.required(opts,"python");
        boolean gurobi = solver.equals("gurobi");
        if (gurobi && !licensed(System.getenv("GRB_LICENSE_FILE")))
            throw new VariantScoreAnalysis.Unavailable(LICENSE);
        if (!Files.isRegularFile(Path.of(exe)) || !Files.isExecutable(Path.of(exe)))
            throw new VariantScoreAnalysis.Unavailable("Set --python to an installed Python 3.11 executable");
        Path helper = Files.writeString(scratch.resolve("fit.py"), PY);
        ProcessBuilder pb = new ProcessBuilder(Path.of(exe).toAbsolutePath().toString(), "-B", "-s",
                "-X", "utf8", helper.toAbsolutePath().toString(), solver);
        pb.directory(scratch.toFile()).redirectOutput(ProcessBuilder.Redirect.DISCARD)
                .redirectError(ProcessBuilder.Redirect.DISCARD);
        var env = pb.environment();
        env.remove("PYTHONPATH");
        env.remove("PYTHONHOME");
        if (!gurobi) env.remove("GRB_LICENSE_FILE");
        env.put("PYTHONSAFEPATH","1");
        env.put("PYTHONHASHSEED","0");
        env.put("MPLCONFIGDIR",scratch.toAbsolutePath().toString());
        env.put("NUMBA_CACHE_DIR",scratch.toAbsolutePath().toString());
        Process child;
        try {
            child = pb.start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Check Python executable permissions");
        }
        try {
            if (!child.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Solver timed out. Increase --timeout");
        } finally {
            if (child.isAlive()) child.destroyForcibly().waitFor();
        }
        switch (child.exitValue()) {
            case 0 -> { }
            case 3 -> throw new VariantScoreAnalysis.Unavailable(
                    "Install docs/literature/causal-fit/requirements.txt with Python 3.11 and check the selected solver");
            case 4 -> throw new VariantScoreAnalysis.Unavailable(LICENSE);
            case 5 -> throw new IOException("Check directed reachability for every input and output");
            case 7 -> throw new IOException("CVXPY could not confirm the requested solver. Check solver configuration");
            case 6 -> throw new IOException("No optimal solution for every seed. Check graph and solver limits");
            default -> throw new IOException("Fit failed. Check network, runtime, memory and selected solver");
        }
        for (Pin pin : pins) pin.check();
        var terms = verify(scratch, solver, nodes.size(), (long)edges.size() + measured.size() + 4);
        var graph = CausalTopology.read(scratch, edges, inputs, outputs);
        CausalReplay.verify(scratch, graph, inputs, outputs, weights, terms);
        for (String f : List.of("fits.tsv","objectives.tsv","runtime.tsv","signal-checks.tsv","objective-checks.tsv",
                "signal-layers.tsv"))
            Files.move(scratch.resolve(f), dir.resolve(f));
        FollowupSupport.removeTree(scratch);
        manifest.put("seeds",100);
        manifest.put("solver_and_objectives_verified",true);
        manifest.put("signal_noise_replayed",true);
        manifest.put("objective_components_replayed",true);
        manifest.put("signal_layers_verified",true);
        manifest.put("flow_bounds_verified",true);
        if (!gurobi) warnings.add("SciPy HiGHS run. The R046 notebook used Gurobi with IntegralityFocus=1. "
                + "Keep these results separate from licensed runs.");
    }

    private static final String LICENSE = "Supply your own licensed gurobipy 11.0.3 installation and set "
            + "GRB_LICENSE_FILE to a readable, valid private license for this model size. No fallback was run";

    static boolean licensed(String file) {
        try {
            return file != null && !file.isBlank() && Path.of(file).isAbsolute()
                    && Files.isRegularFile(Path.of(file)) && Files.isReadable(Path.of(file)) && Files.size(Path.of(file)) > 0;
        } catch (IOException | InvalidPathException | SecurityException ex) {
            return false;
        }
    }

    private static final Map<String,String> CORE_VERSIONS = Map.of(
            "liana","1.0.4", "corneto","0.9.1a5", "cvxpy","1.3.1",
            "numpy","1.24.4", "scipy","1.10.1", "pandas","2.0.3");
    private static final String GUROBI_VERSION = "11.0.3";

    private static void verifyRuntime(Path path, String solver) throws IOException {
        var versions = new HashMap<String,String>();
        try (var in = open(path.resolve("runtime.tsv"),"package","version")) {
            for (var row : in) {
                if (versions.putIfAbsent(field(row,"package"),field(row,"version")) != null)
                    throw new IOException("Duplicate runtime package. Check runtime.tsv and the pinned environment");
            }
        }
        String python = versions.remove("python");
        var expected = new HashMap<>(CORE_VERSIONS);
        if (solver.equals("gurobi")) expected.put("gurobipy",GUROBI_VERSION);
        if (python == null || !python.matches("3\\.11\\.[0-9]+") || !expected.equals(versions))
            throw new IOException("Runtime versions differ from the requested solver profile. Restore the pinned environment");
    }

    static CausalReplay.Terms[] verify(Path path, String solver, int maxNodes, long maxEdges) throws IOException {
        if (!Set.of("scipy","gurobi").contains(solver)) throw new IOException("Specify scipy or gurobi");
        String requested = solver.toUpperCase(Locale.ROOT);
        int count = 0;
        var terms = new CausalReplay.Terms[100];
        double[] noise = new double[100], flow = new double[100];
        try (var in = open(path.resolve("objectives.tsv"),"seed","status","solver","total","loss","edge","node","noise")) {
            for (var row : in) {
                if (count >= noise.length || !field(row,"seed").equals(Integer.toString(count)) || !field(row,"status").equals("optimal"))
                    throw new IOException("Incomplete optimal fits. Check seed order and solver status");
                if (!requested.equals(field(row,"solver")))
                    throw new IOException("Unexpected solver at seed " + count + ". Check the selected solver");
                double total = number(field(row,"total"),"total");
                flow[count] = number(field(row,"edge"),"edge");
                noise[count] = number(field(row,"noise"),"noise");
                double loss = number(field(row,"loss"),"loss"), node = number(field(row,"node"),"node");
                terms[count] = new CausalReplay.Terms(total,loss,flow[count],node,noise[count]);
                double calculated = loss + 0.2 * flow[count] + node + noise[count];
                double tolerance = 1e-10 + 1e-12 * Math.max(Math.abs(total),Math.abs(calculated));
                if (!Double.isFinite(calculated) || Math.abs(total - calculated) > tolerance)
                    throw new IOException("Inconsistent objective total at seed " + count
                            + ". Check the pinned solver and edge penalty");
                count++;
            }
        }
        if (count != 100) throw new IOException("Expected 100 objectives");
        verifyRuntime(path, solver);
        CausalSignals.verify(path, noise, flow, maxNodes, maxEdges);
        return terms;
    }

    private static final String PY = """
            import sys
            if sys.version_info[:2] != (3, 11):
                sys.exit(3)
            import csv, gzip, math, platform, struct
            from importlib.metadata import version
            solver = sys.argv[1]
            gu = solver == 'gurobi'
            pins = dict(liana='1.0.4', corneto='0.9.1a5', cvxpy='1.3.1', numpy='1.24.4',
                        scipy='1.10.1', pandas='2.0.3')
            if not gu:
                sys.modules['gurobipy'] = None
            else:
                try:
                    if version('gurobipy') != '11.0.3':
                        sys.exit(4)
                    import gurobipy as gp
                    with gp.Env(empty=True) as env:
                        env.setParam('OutputFlag', 0)
                        env.start()
                    pins['gurobipy'] = version('gurobipy')
                except Exception:
                    sys.exit(4)
            try:
                if any(version(k) != v for k,v in pins.items()):
                    sys.exit(3)
                import cvxpy as cp, liana as li, corneto, numpy as np, pandas as pd
                if solver.upper() not in cp.installed_solvers():
                    sys.exit(4 if gu else 3)
            except Exception:
                sys.exit(3)

            def read(name):
                with open(name, encoding='utf8') as f:
                    return list(csv.reader(f, delimiter='\\t'))

            def scores(name):
                return {k: float(v) for k, v in read(name)}

            pkn = pd.DataFrame([(s, int(m), t) for s,m,t in read('network')], columns=['source','mor','target'])
            x, y, w = map(scores, ['inputs','outputs','weights'])
            try:
                graph = li.mt.build_prior_network(pkn, x, y, verbose=False)
                if (x.keys() | y.keys()) - set(graph.vertices):
                    sys.exit(5)
            except ValueError:
                sys.exit(5)
            with open('runtime.tsv','w',newline='') as f:
                csv.writer(f,delimiter='\\t').writerows([('package','version'),('python',platform.python_version()),*pins.items()])

            # Match _extended_carnival_problem's single condition in score table order.
            from corneto.methods.signflow import create_flow_graph
            data = {k: ('P', v) for k, v in x.items()}
            data.update({k: ('M', v) for k, v in y.items()})
            aug = create_flow_graph(graph, {'c0': data})
            with open('vertices.tsv','w',newline='',encoding='utf8') as vf, open('edges.tsv','w',newline='',encoding='utf8') as ef:
                vertices = csv.writer(vf, delimiter='\\t')
                vertices.writerow(['node'])
                vertices.writerows((v,) for v in aug.vertices)
                edges = csv.writer(ef, delimiter='\\t')
                edges.writerow(['source','target','sign'])
                for (s,t), meta in zip(aug.edges, aug.edge_properties, strict=True):
                    edges.writerow([next(iter(s),''), next(iter(t),''), int(meta.get('interaction',0))])

            # CORNETO discards the CVXPY problem. Observe the status without altering solve options.
            solve = cp.Problem.solve
            def checked(problem, *args, **kwargs):
                value = solve(problem, *args, **kwargs)
                if problem.solver_stats is None or problem.solver_stats.solver_name != solver.upper():
                    sys.exit(7)
                if problem.status != cp.OPTIMAL or value is None or not math.isfinite(value):
                    sys.exit(6)
                values.append(value)
                return value
            cp.Problem.solve = checked
            options = dict(MIPGap=0, IntegralityFocus=1) if gu else dict(scipy_options={'mip_rel_gap':0.0})
            unmeasured = len(set(graph.vertices) - x.keys() - y.keys())
            with (open('objectives.tsv','w',newline='') as f, open('fits.tsv','w',newline='') as fits,
                  gzip.open('signals.bin.gz','wb',compresslevel=1) as signals,
                  gzip.open('states.bin.gz','wb',compresslevel=1) as states):
                signals.write(struct.pack('>i', unmeasured))
                writer = csv.writer(f,delimiter='\\t')
                writer.writerow(['seed','status','solver','total','loss','edge','node','noise'])
                for seed in range(100):
                    values = []
                    try:
                        df, P = li.mt.find_causalnet(graph, x, y, w, node_cutoff=.1, min_penalty=.1,
                                     max_penalty=1, edge_penalty=.2, seed=seed, solver=solver, verbose=False, **options)
                    except Exception as e:
                        if gu and isinstance(e, gp.GurobiError) and e.errno in (10009, 10010):
                            sys.exit(4)
                        raise
                    parts = [float(np.asarray(o.value).item()) for o in P.objectives]
                    if len(values) != 1 or len(parts) != 4 or df.empty or not all(map(math.isfinite, parts)):
                        sys.exit(6)
                    # Retain original augmented order and small residuals only in private scratch.
                    a = P.symbols['reaction_sends_activation_c0'].value
                    b = P.symbols['reaction_sends_inhibition_c0'].value
                    signals.write(struct.pack('>ii', seed, len(a)))
                    signals.write(np.column_stack((a,b)).astype('>f8').tobytes())
                    states.write(struct.pack('>iii', seed, len(aug.vertices), len(aug.edges)))
                    for left, right in [('species_activated_c0','species_inhibited_c0'), ('_flow_ipos','_flow')]:
                        pair = (P.symbols[left].value, P.symbols[right].value)
                        states.write(np.column_stack(pair).astype('>f8').tobytes())
                    writer.writerow([seed,'optimal',solver.upper(),values[0],*parts])
                    df['seed'] = seed
                    df.to_csv(fits, sep='\\t', index=False, header=seed==0)
            """;
}
