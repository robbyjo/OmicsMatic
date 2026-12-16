/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Human atlas R046. Match expression to pseudotimes and run the original per-gene pair aligner. */
final class Genes2GenesCli {
    private Genes2GenesCli() {}

    private static final String HELP = """
            genes2genes align --reference FILE --query FILE --cells FILE --grid FILE
              --genes FILE --python EXE --out NEW [--scale counts|log] [--timeout 3600]
              Use optbinning pseudotime --points 14, then its cells.tsv and grid.tsv.
              Each expression TSV has cell and one column per gene. Supply an ordered gene TSV.
              counts (default) filters at three cells before normalization to 10000 and log1p.
              log accepts previously filtered, normalized log1p expression.
              Requires the original Genes2Genes v0.1.0 and matching dependencies.
              SKIP3. Restore the missing input or runtime. FAIL2. Check WARNINGS.md,
              fix input or runtime problems and retry in a new directory. See docs/genes2genes.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!"align".equals(args[0])) throw new IllegalArgumentException("Use genes2genes align");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("reference","query","cells","grid","genes","python","out","scale","timeout"));
            return VariantScoreAnalysis.execute("genes2genes","align",options,out,err,
                    (dir,m,w) -> analyze(options,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See genes2genes --help.");
            return 2;
        }
    }

    private static final List<String> KEYS = List.of("reference","query");

    static int grid(Path path) throws IOException {
        List<Double> times = new ArrayList<>();
        try (var file = open(path,"point","pseudotime")) {
            for (var row : file) {
                if (!field(row,"point").equals(Integer.toString(times.size())))
                    throw new IOException("Grid points must be consecutive from zero");
                times.add(number(field(row,"pseudotime"),"pseudotime"));
            }
        }
        int n = times.size();
        if (n<2) throw new IOException("Supply at least two grid points");
        for (int i=0;i<n;i++)
            if (Math.abs(times.get(i)-(double)i/(n-1))>1e-14)
                throw new IOException("Use the uniform OptBinning grid.tsv, not adaptive cut points");
        return n;
    }

    private static Map<String, Map<String,Double>> cells(Path path) throws IOException {
        Map<String, Map<String,Double>> data = new LinkedHashMap<>();
        for (String key : KEYS) data.put(key, new LinkedHashMap<>());
        try (var file = open(path,"trajectory","cell","pseudotime")) {
            for (var row : file) {
                var key = field(row,"trajectory");
                if (!data.containsKey(key)) throw new IOException("Unknown trajectory " + key);
                double x = number(field(row,"pseudotime"),"pseudotime");
                if (x<0 || x>1) throw new IOException("Pseudotime outside [0,1]");
                if (data.get(key).putIfAbsent(field(row,"cell"),x)!=null)
                    throw new IOException("Duplicate cell ID in " + key);
            }
        }
        for (var e : data.entrySet()) {
            var times = e.getValue().values();
            if (times.size()<3 || Collections.min(times)!=0 || Collections.max(times)!=1)
                throw new IOException("Use at least three cells spanning [0,1] in " + e.getKey());
        }
        return data;
    }

    private static List<String> genes(Path path) throws IOException {
        var genes = new LinkedHashSet<String>();
        try (var file = open(path,"gene")) {
            for (var row : file) {
                String gene = field(row,"gene");
                if (!genes.add(gene) || gene.equals("cell") || gene.equals("pseudotime"))
                    throw new IOException("Duplicate or reserved gene " + gene);
            }
        }
        if (genes.isEmpty()) throw new IOException("Include at least one gene");
        return List.copyOf(genes);
    }

    private static double expression(String value, String name, boolean counts) throws IOException {
        double v = number(value,name);
        if (v<0 || (counts && v!=Math.rint(v))) throw new IOException("Invalid expression for " + name);
        return v;
    }

    // First identify detected features across the full cohort. Retain the library denominator
    // from all eligible features, including those outside the selected panel.
    static void prepare(Path path, Map<String,Double> times, List<String> genes, boolean counts,
                        Path scratch, String key, Map<String,Object> m) throws IOException {
        Map<String,Integer> detected = new LinkedHashMap<>();
        Set<String> seen = new HashSet<>();
        try (var file = open(path,"cell")) {
            for (String g : file.getHeaderNames()) if (!g.equals("cell")) detected.put(g,0);
            for (var row : file) {
                String id = field(row,"cell");
                if (!times.containsKey(id) || !seen.add(id)) throw new IOException("Unknown or duplicate " + key + " cell " + id);
                for (var e : detected.entrySet()) {
                    String g = e.getKey();
                    if (expression(field(row,g),g,counts)>0) e.setValue(e.getValue()+1);
                }
            }
        }
        if (seen.size()!=times.size()) throw new IOException("Missing " + key + " expression rows");
        int total = detected.size();
        detected.values().removeIf(n -> n<3);
        for (String gene : genes) if (!detected.containsKey(gene))
            throw new IOException("Require " + gene + " detected in three or more " + key + " cells");
        var matrix = new HashMap<String,double[]>();
        try (var file = open(path,"cell")) {
            for (var row : file) {
                double size = 0;
                if (counts) {
                    for (String g : detected.keySet()) size+=expression(field(row,g),g,true);
                    if (!Double.isFinite(size) || size<=0) throw new IOException("Check " + key + " library size after filtering");
                }
                double[] values = new double[genes.size()];
                for (int j=0;j<genes.size();j++) {
                    String gene = genes.get(j);
                    double v = expression(field(row,gene),gene,counts);
                    values[j] = counts ? v/(size/10000.0) : v;
                }
                matrix.put(field(row,"cell"),values);
            }
        }
        var header = new ArrayList<>(List.of("cell","pseudotime"));
        header.addAll(genes);
        try (var table = output(scratch,key+".tsv",header.toArray(String[]::new))) {
            for (var e : times.entrySet()) {
                Object[] row = new Object[header.size()];
                row[0] = e.getKey(); row[1] = e.getValue();
                double[] values = matrix.get(e.getKey());
                for (int j=0;j<values.length;j++) row[j+2]=values[j];
                table.printRecord(row);
            }
        }
        m.put(key+"_cells",times.size());
        m.put(key+"_input_features",total);
        m.put(key+"_features_detected_in_three_cells",detected.size());
    }
    static double pathSimilarity(String path, int n) throws IOException {
        int ref=0, query=0, matched=0;
        for (int i=0;i<path.length();i++) {
            switch (path.charAt(i)) {
                case 'M' -> { ref++; query++; matched++; }
                case 'W' -> { ref++; matched++; }
                case 'V' -> { query++; matched++; }
                case 'I' -> query++;
                case 'D' -> ref++;
                default -> throw new IOException("Invalid Genes2Genes alignment state");
            }
        }
        if (ref!=n || query!=n) throw new IOException("Alignment does not span both grids");
        return (double)matched/path.length();
    }

    static boolean selected(double similarity, double cost) { return similarity<=0.5 && cost>=30; }

    private static void publish(Path dir, Path scratch, List<String> genes, int n,
                                Map<String,Object> m) throws IOException {
        int i=0, chosen=0;
        try (var src=open(scratch.resolve("results.tsv"),"gene","alignment","similarity","cost","l2fc");
             var dest=output(dir,"alignments.tsv","gene","alignment","similarity","cost","l2fc","r046_selected")) {
            for (var r : src) {
                String gene = field(r,"gene");
                if (i>=genes.size() || !gene.equals(genes.get(i++))) throw new IOException("Unexpected gene order");
                String path = field(r,"alignment");
                double sim=number(field(r,"similarity"),"similarity");
                // The original implementation rounds a percentage to two decimals, then divides by 100.
                if (Math.abs(pathSimilarity(path,n)-sim)>0.00005000001)
                    throw new IOException("Path and reported similarity disagree for " + gene);
                double cost=number(field(r,"cost"),"cost");
                boolean flag=selected(sim,cost);
                if (flag) chosen++;
                dest.printRecord(gene,path,sim,cost,number(field(r,"l2fc"),"l2fc"),flag);
            }
        }
        if (i!=genes.size()) throw new IOException("Missing per-gene output");
        m.put("r046_selected",chosen);
        String aggregate = Files.readString(scratch.resolve("aggregate.txt"));
        double similarity = pathSimilarity(aggregate,n);
        try (var t=output(dir,"aggregate.tsv","genes","alignment","similarity")) {
            t.printRecord(genes.size(),aggregate,similarity);
        }
        Path trends=scratch.resolve("trends.tsv");
        try (var src=open(trends,"gene","trajectory","point","pseudotime","density","mean","sd")) {
            var rows=src.iterator();
            for (var gene : genes) for (var key : KEYS) for (int j=0;j<n;j++) {
                if (!rows.hasNext()) throw new IOException("Incomplete trajectory trends");
                var row=rows.next();
                if (!gene.equals(field(row,"gene")) || !key.equals(field(row,"trajectory"))
                        || !Integer.toString(j).equals(field(row,"point"))
                        || Math.abs(number(field(row,"pseudotime"),"pseudotime")-(double)j/(n-1))>1e-14)
                    throw new IOException("Unexpected trajectory trend order");
                double density=number(field(row,"density"),"density");
                if (!(density>0 && density<=1) || number(field(row,"sd"),"sd")<=0)
                    throw new IOException("Invalid interpolation density or standard deviation");
                number(field(row,"mean"),"mean");
            }
            if (rows.hasNext()) throw new IOException("Extra trend rows");
        }
        Files.move(trends,dir.resolve("trends.tsv"));
        Files.move(scratch.resolve("versions.tsv"),dir.resolve("versions.tsv"));
    }

    private static void analyze(Map<String,String> options, Path dir, Map<String,Object> m,
                                List<String> warnings) throws Exception {
        String scale=options.getOrDefault("scale","counts");
        if (!Set.of("counts","log").contains(scale)) throw new IOException("Use --scale counts or log");
        int timeout=positive(options.getOrDefault("timeout","3600"),"timeout");
        Map<String,Pin> pins=new LinkedHashMap<>();
        for (String name : List.of("cells","grid","genes","reference","query")) pins.put(name,input(options,name));
        var times=cells(pins.get("cells").path());
        int n=grid(pins.get("grid").path());
        var genes=genes(pins.get("genes").path());
        Path scratch=Files.createDirectory(dir.resolve("provider"));
        for (var key : KEYS) prepare(pins.get(key).path(),times.get(key),genes,scale.equals("counts"),scratch,key,m);
        Pin python=input(options,"python");
        pins.put("python",python);
        Path script=scratch.resolve("run.py"), log=dir.resolve("provider.log");
        Files.writeString(script,SCRIPT);
        m.put("script_sha256",FollowupSupport.hash(script));
        m.put("engine","Genes2Genes v0.1.0 2c4e71a1ff13d23a3ecc986da0c8aa9843fe4efa");
        m.put("grid_points",n);
        m.put("scale",scale);
        m.put("genes",genes.size());
        m.put("weight_by_cell_density",true);
        m.put("window_size",0.1);
        m.put("state_parameters",List.of(0.99,0.1,0.7));
        for (var p : pins.entrySet()) {
            p.getValue().check();
            m.put(p.getKey()+"_sha256",p.getValue().sha256());
        }
        int code=process(List.of(python.path().toString(),"-I","-B","-X","utf8","run.py",Integer.toString(n),scale),log,scratch,timeout);
        for (var p : pins.values()) p.check();
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Install Genes2Genes v0.1.0 with the pinned dependencies in docs/genes2genes.md. " + diagnostic(log));
        if (code!=0) throw new IOException("Genes2Genes failed with exit " + code + ". Inspect Python and inputs. " + diagnostic(log));
        for (String file : List.of("results.tsv","aggregate.txt","trends.tsv","versions.tsv"))
            if (!Files.isRegularFile(scratch.resolve(file))) throw new IOException("Missing Genes2Genes result " + file);
        publish(dir,scratch,genes,n,m);
        if (Files.size(log)>0) warnings.add("WARNING. Review Genes2Genes messages in provider.log and check versions.tsv.");
        FollowupSupport.removeTree(scratch);
    }

    private static final String SCRIPT = """
            import csv, os, sys, hashlib
            from pathlib import Path
            from importlib.metadata import version
            for key in ('MPLCONFIGDIR','NUMBA_CACHE_DIR','XDG_CACHE_HOME'):
                os.environ[key] = str(Path.cwd()/key)
            for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
                os.environ[key] = '1'
            os.environ['MPLBACKEND'] = 'Agg'
            try:
                # Preload QDLDL via OSQP before OR-Tools to avoid a Windows native import failure.
                import osqp
                import numpy as np, pandas as pd
                import genes2genes as g2g
                from genes2genes import Main, ClusterUtils
                root = Path(g2g.__file__).parent
                hashes = {
                    'Main': 'e27efaa2cc2c46bd71331c5052661ca6471569d1c75ea70c8f2e91cd8fe1754f',
                    'TimeSeriesPreprocessor': '089757f3751424d65f1434c041becb23ad912999a9e1bd759775a7f28a36cfb4',
                    'ClusterUtils': '05160a64c92c434021b56e2386926f14d181fc282a42f466424beeec0145ffa0',
                    'OrgAlign': 'f2801352ec8fe21cb1ee72b7abe4188281f31a0911bdfbdbd0321913c4d5f89b',
                    'MyFunctions': '1dab55d7aceacc61bf6726495d93427e24222abf1956f2d84e1358abc2f559ee'
                }
                if g2g.__version__ != '0.1.0' or any(
                        hashlib.sha256((root/(name+'.py')).read_bytes().replace(b'\\r\\n',b'\\n')).hexdigest() != digest
                        for name,digest in hashes.items()):
                    raise ImportError('Use the original Teichlab Genes2Genes v0.1.0 source')
                with open('versions.tsv','w',encoding='utf8',newline='') as f:
                    w = csv.writer(f, delimiter='\\t')
                    w.writerows([['package','version'],['python',sys.version.split()[0]]])
                    for name in ('genes2genes','anndata','numpy','pandas','torch','gpytorch','scipy','scikit-learn','scanpy','optbinning','osqp','ortools','ipython'):
                        w.writerow([name,version(name)])
            except Exception as e:
                print('Unavailable Genes2Genes runtime:', type(e).__name__, e)
                sys.exit(3)

            def load(name):
                with open(name+'.tsv',encoding='utf8',newline='') as f:
                    rows = csv.reader(f, delimiter='\\t')
                    genes = next(rows)[2:]
                    body = list(rows)
                x = np.asarray([r[1:] for r in body], dtype=np.float64)
                # Match Scanpy's NumPy log1p. Even round-off can change a tied optimal path.
                if sys.argv[2] == 'counts':
                    np.log1p(x[:,1:],out=x[:,1:])
                return pd.DataFrame(x[:,1:],index=[r[0] for r in body],columns=genes), x[:,0]

            ref, rt = load('reference')
            qry, qt = load('query')
            genes = list(ref.columns)
            grid = np.linspace(0, 1, int(sys.argv[1]))
            aligner = Main.RefQueryAligner(ref, rt, qry, qt, genes, len(grid))
            aligner.WEIGHT_BY_CELL_DENSITY = True
            aligner.WINDOW_SIZE = 0.1
            aligner.state_params = [0.99, 0.1, 0.7]
            aligner.optimal_binning = True
            aligner.opt_binning_S = grid
            aligner.opt_binning_T = grid
            aligner.align_all_pairs_no_thread_version()
            with open('results.tsv','w',encoding='utf8',newline='') as results, open('trends.tsv','w',encoding='utf8',newline='') as trends:
                w = csv.writer(results,delimiter='\\t')
                wt = csv.writer(trends,delimiter='\\t')
                w.writerow(['gene','alignment','similarity','cost','l2fc'])
                wt.writerow(['gene','trajectory','point','pseudotime','density','mean','sd'])
                for gene in genes:
                    r = aligner.results_map[gene]
                    fold = np.log2(np.mean(ref[gene].values)/np.mean(qry[gene].values))
                    w.writerow([gene,r.alignment_str,r.match_percentage/100,float(r.fwd_DP.opt_cost),fold])
                    for key,series in [('reference',r.S),('query',r.T)]:
                        for i,t in enumerate(grid):
                            wt.writerow([gene,key,i,t,series.cell_densities[i],series.intpl_means[i],series.intpl_stds[i]])
            avg, path = ClusterUtils.get_cluster_average_alignments(aligner,genes)
            Path('aggregate.txt').write_text(avg,encoding='ascii')
            """;
}
