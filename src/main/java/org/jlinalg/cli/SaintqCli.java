/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Original SAINTq fragment scorer plus independent selection of existing results. */
final class SaintqCli {
    private SaintqCli() {}
    private static final Set<String> RELEASE = Set.of(
            "b49ab00f2740fe7e765aca43ad83790e5fc052a8c838a89595ccf59d1539ee95",
            "1c760ce90d57ce970af62867136c1d5ae8610314d174cc68ba7b0e98cf9b7ab8");
    private static final String PARAMETERS = """
            normalize_control=false
            input_filename=matrix.tsv
            input_level=fragment
            protein_colname=Protein
            pep_colname=Peptide
            frag_colname=Fragment
            compress_n_ctrl=100
            compress_n_rep=100
            min_n_pep=3
            best_prop_pep=0.5
            min_n_frag=3
            best_prop_frag=0.5
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    saintq score --matrix FRAGMENTS.tsv --executable SAINTQ_0.0.4 [--timeout 900] --out NEW
                    saintq select --scores SCORES.tsv --out NEW
                    Either accepts --bfdr 0.0025 (strict upper bound). Scores require Bait, Prey, AvgP, BFDR.
                    Supply the original unmodified release executable and three-header fragment matrix.
                    See docs/literature/saintq.md for the example parameters and limitations.
                    SKIP3 missing prerequisite, FAIL2 invalid calculation. Check WARNINGS.md before retrying.""");
            return 0;
        }
        try {
            Set<String> keys = switch (args[0]) {
                case "select" -> Set.of("scores","bfdr","out");
                case "score" -> Set.of("matrix","bfdr","executable","timeout","out");
                default -> throw new IllegalArgumentException("Choose score or select");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), keys);
            return VariantScoreAnalysis.execute("saintq",args[0],opts,out,err,(dir,m,w) -> {
                double limit = probability(opts.getOrDefault("bfdr","0.0025"),"bfdr");
                m.put("bfdr_strictly_below",limit);
                if (args[0].equals("select")) {
                    var scores = input(opts,"scores");
                    m.put("scores_sha256",scores.sha256());
                    select(scores.path(),dir,limit,null,m,w);
                    scores.check();
                } else {
                    var matrix = input(opts,"matrix");
                    m.put("matrix_sha256",matrix.sha256());
                    if (!opts.containsKey("executable"))
                        throw new VariantScoreAnalysis.Unavailable("Supply --executable from saintq_v0.0.4.tar.gz");
                    var exe = input(opts,"executable");
                    if (!RELEASE.contains(exe.sha256())) throw new IOException("Use the original SAINTq v0.0.4 release binary");
                    m.put("saintq_0.0.4_sha256",exe.sha256());
                    Path scratch = Files.createDirectory(dir.resolve("scoring"));
                    Path staged = Files.copy(matrix.path(),scratch.resolve("matrix.tsv"));
                    if (!matrix.sha256().equals(FollowupSupport.hash(staged))) throw new IOException("Matrix changed");
                    Design design = inspect(staged,m);
                    Files.writeString(scratch.resolve("params.txt"),PARAMETERS);
                    Path log = dir.resolve("saintq.log");
                    int code = process(List.of(exe.path().toString(),"params.txt"),log,scratch,
                            positive(opts.getOrDefault("timeout","900"),"timeout"));
                    exe.check();
                    matrix.check();
                    Path result = scratch.resolve("scores_list__matrix.tsv__.tsv");
                    if (code != 0 || !Files.isRegularFile(result))
                        throw new IOException("SAINTq exited " + code + ". Check input and runtime. " + diagnostic(log));
                    select(result,dir,limit,design,m,w);
                    Files.move(result,dir.resolve("scores.tsv"));
                    Files.move(scratch.resolve("params.txt"),dir.resolve("params.txt"));
                    FollowupSupport.removeTree(scratch);
                    w.add("SAINTq v0.0.4 uses the release fragment example settings. Check sensitivity at the BFDR boundary. "
                            + "Release binaries can differ from the bundled example. Review saintq.log.");
                }
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See saintq --help.");
            return 2;
        }
    }

    private record Design(Map<String,Integer> replicates, Set<String> proteins) {}

    private static String[] header(BufferedReader reader) throws IOException {
        String line = reader.readLine();
        if (line == null) throw new IOException("Expected three tab-separated matrix headers");
        return line.split("\t",-1);
    }

    private static final java.util.regex.Pattern DECIMAL = java.util.regex.Pattern.compile(
            "[+]?(?:[0-9]+(?:[.][0-9]*)?|[.][0-9]+)(?:[eE][+-]?[0-9]+)?");

    private static Design inspect(Path path, Map<String,Object> m) throws IOException {
        var test = new LinkedHashMap<String,Integer>();
        var control = new HashSet<String>();
        var ids = new HashSet<String>();
        var proteins = new HashSet<String>();
        try (var reader = Files.newBufferedReader(path)) {
            String[] kinds = header(reader), baits = header(reader), labels = header(reader);
            int n = labels.length;
            if (n < 5 || kinds.length != n || baits.length != n ||
                    !Arrays.equals(Arrays.copyOf(labels,3),new String[]{"Protein","Peptide","Fragment"}))
                throw new IOException("Expected equal-width Protein, Peptide, Fragment headers and sample columns");
            for (int i=0;i<3;i++) if (!kinds[i].isEmpty() || !baits[i].isEmpty())
                throw new IOException("Start the first two lines with three empty fields");
            for (int j=3;j<n;j++) {
                String b = baits[j];
                if (b.isBlank() || labels[j].isBlank() || !ids.add(labels[j]))
                    throw new IOException("Use named baits and unique sample names");
                if ((test.containsKey(b) || control.contains(b)) &&
                        (!b.equals(baits[j-1]) || !kinds[j].equals(kinds[j-1])))
                    throw new IOException("Keep replicates of each bait consecutive with one role");
                switch (kinds[j]) {
                    case "C" -> control.add(b);
                    case "T" -> test.merge(b,1,Integer::sum);
                    default -> throw new IOException("Expected C or T for " + labels[j]);
                }
            }
            if (test.isEmpty() || control.isEmpty()) throw new IOException("Include both control and test columns");
            int features = 0;
            boolean[] observed = new boolean[n];
            String line;
            while ((line = reader.readLine()) != null) {
                String[] cells = line.split("\t",-1);
                features++;
                if (cells.length != n || cells[0].isBlank() || cells[1].isBlank() || cells[2].isBlank())
                    throw new IOException("Check width and three identifiers at fragment row " + features);
                proteins.add(cells[0]);
                for (int j=3;j<n;j++) {
                    if (cells[j].isEmpty()) continue;
                    double value = number(cells[j],labels[j]);
                    if (value < 0 || !DECIMAL.matcher(cells[j]).matches())
                        throw new IOException("Use nonnegative decimal intensities at fragment row " + features);
                    observed[j] |= value > 0;
                }
            }
            for (int j=3;j<n;j++) if (!observed[j]) throw new IOException("No positive intensities for " + labels[j]);
            m.put("fragment_rows",features);
            m.put("proteins",proteins.size());
            m.put("samples",ids.size());
        }
        return new Design(test,proteins);
    }

    private static double probability(String s, String name) throws IOException {
        double p = number(s,name);
        if (p < 0 || p > 1) throw new IOException(name + " must be in [0,1]");
        return p;
    }

    private static void select(Path file, Path dir, double limit, Design design, Map<String,Object> m,
                               List<String> warnings) throws IOException {
        var pairs = new HashSet<List<String>>();
        int passed = 0, ties = 0;
        try (var in = open(file,"Bait","Prey","AvgP","BFDR");
             var out = output(dir,"selected.tsv",in.getHeaderNames().toArray(String[]::new))) {
            for (var row : in) {
                String b = field(row,"Bait"), p = field(row,"Prey");
                if (!pairs.add(List.of(b,p))) throw new IOException("Duplicate bait and prey at " + row.getRecordNumber());
                if (design != null) {
                    if (!design.proteins.contains(p) ||
                            design.replicates.getOrDefault(b,-1) != positive(field(row,"#Rep"),"#Rep"))
                        throw new IOException("Unexpected SAINTq identifiers or replicate count");
                    String[] counts = field(row,"#Frag").split("\\|",-1);
                    if (positive(field(row,"#Pep"),"#Pep") != counts.length)
                        throw new IOException("Inconsistent peptide and fragment counts");
                    for (String count : counts) positive(count,"#Frag");
                }
                probability(field(row,"AvgP"),"AvgP");
                double fdr = probability(field(row,"BFDR"),"BFDR");
                if (fdr == limit) ties++;
                if (fdr < limit) {
                    out.printRecord(row.toList().toArray());
                    passed++;
                }
            }
        }
        if (pairs.isEmpty() || (design != null && pairs.size() !=
                (long)design.proteins.size() * design.replicates.size()))
            throw new IOException("Empty or incomplete SAINTq score table");
        m.put("scored_pairs",pairs.size());
        m.put("selected_pairs",passed);
        m.put("excluded_at_boundary",ties);
        if (ties > 0) warnings.add("Excluded " + ties + " ties at the strict BFDR cutoff. Review score precision.");
        if (passed == 0) warnings.add("No pairs passed the requested BFDR cutoff.");
    }
}
