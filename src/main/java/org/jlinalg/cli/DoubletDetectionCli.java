/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import jdistlib.HyperGeometric;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Human single-library R045 RNA doublet calls. Includes native scoring of saved partitions. */
final class DoubletDetectionCli {
    private DoubletDetectionCli() {}
    private static final String HELP = """
            doubletdetection fit --counts COUNTS.tsv --python EXE --out NEW
              Use one post-Scrublet RNA library, columns cell,gene,count in TSV, one positive
              count per nonzero entry. Keep cells contiguous and use integer counts.
              --iterations 25 --seed 0 --timeout 86400. PhenoGraph, standard scaling, 30 PCs.
            doubletdetection score --partitions PARTITIONS.tsv --out NEW
              Native rescoring of fit output (cell,kind,iter1,iter2,...). Use observed or
              synthetic as kind. Community -1 is unassigned. A synthetic row is an iteration slot.
            Both accept --p 1e-16 --voter 0.3. Only call zero is retained. Review masked calls.
            SKIP3. Restore inputs and DoubletDetection 4.2 with PhenoGraph 1.5.7 for fit.
            FAIL2. Correct data, options or execution errors. Use a fresh --out.
            See docs/literature/doubletdetection.md for versions, formats and limits.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var allowed = switch (args[0]) {
                case "fit" -> Set.of("counts","python","out","iterations","p","voter","seed","timeout");
                case "score" -> Set.of("partitions","out","p","voter");
                default -> throw new IllegalArgumentException("Choose fit or score");
            };
            var o = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("doubletdetection",args[0],o,out,err,(dir,manifest,warnings) -> {
                double p = FollowupSupport.number(o,"p",1e-16);
                double voter = FollowupSupport.number(o,"voter",.3);
                if (p <= 0 || p > 1 || voter < 0 || voter > 1)
                    throw new IOException("Require 0 < p <= 1 and 0 <= voter <= 1");
                manifest.put("p", p);
                manifest.put("voter", voter);
                boolean fit = args[0].equals("fit");
                Pin file = input(o,fit ? "counts" : "partitions");
                manifest.put("input_sha256",file.sha256());
                Path partitions = file.path();
                if (fit) partitions = classify(file.path(), o, dir, manifest, warnings, p, voter);
                score(partitions, dir, p, voter, fit, manifest, warnings);
                file.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See doubletdetection --help.");
            return 2;
        }
    }

    private static String identifier(String value) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Use nonblank identifiers without control characters or surrounding spaces");
        return value;
    }

    private static Path classify(Path input, Map<String,String> o, Path dir, Map<String,Object> m,
                                 List<String> warnings, double p, double voter) throws Exception {
        int times = FollowupSupport.integer(o,"iterations",25,2,1000);
        int seed = FollowupSupport.integer(o,"seed",0,0,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(o,"timeout",86400,1,604800);
        String python = FollowupSupport.executable(FollowupSupport.required(o,"python"));
        Set<String> cells = new LinkedHashSet<>();
        Map<String,Integer> genes = new HashMap<>();
        var seen = new HashSet<Integer>();
        Path bin = dir.resolve("counts.bin");
        try (var t = open(input,"cell","gene","count");
             var data = new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(bin)))) {
            String last = null;
            for (var r : t) {
                String cell = identifier(field(r,"cell"));
                if (!cell.equals(last)) {
                    if (!cells.add(cell)) throw new IOException("Keep all counts for cell " + cell + " together");
                    seen.clear();
                    last = cell;
                }
                int gene = genes.computeIfAbsent(identifier(field(r,"gene")), key -> genes.size());
                if (!seen.add(gene)) throw new IOException("Duplicate cell and gene at row " + r.getRecordNumber());
                data.writeInt(cells.size() - 1);
                data.writeInt(gene);
                data.writeInt(positive(field(r,"count"),"count"));
            }
        }
        int n = cells.size();
        if (n + n / 4 <= 30 || genes.size() < 30)
            throw new IOException("Provide at least 25 cells and 30 expressed genes for 30 PCs and 30 neighbors");
        m.put("genes",genes.size());
        m.put("seed",seed);
        m.put("engine","DoubletDetection 4.2, PhenoGraph 1.5.7, standard scaling");
        Path log = dir.resolve("engine.log");
        int rc = process(List.of(python,"-I","-B","-X","utf8","-c",DoubletDetectionRuntime.CODE,
                Integer.toString(n), Integer.toString(genes.size()), Integer.toString(times),
                Integer.toString(seed), Double.toString(p), Double.toString(voter)),log,dir,timeout);
        if (rc == 3) throw new VariantScoreAnalysis.Unavailable("Install the pinned environment in docs/literature/doubletdetection.md. " + diagnostic(log));
        if (rc != 0) throw new IOException("Classifier exited " + rc + ". Check library counts and runtime. " + diagnostic(log));
        Path classes = dir.resolve("classes.tsv"), result = dir.resolve("partitions.tsv");
        if (!Files.isRegularFile(classes) || !Files.isRegularFile(dir.resolve("provider.tsv"))
                || !Files.isRegularFile(dir.resolve("versions.tsv")))
            throw new IOException("Missing classifier outputs. Verify --python and the runtime");
        var names = cells.iterator();
        try (var reader = Files.newBufferedReader(classes);
             var table = output(dir,"partitions.tsv",header(times,"kind"))) {
            for (int i = 0; i < n + n/4; i++) {
                var values = line(reader, times);
                var fields = new Object[times + 2];
                fields[0] = i < n ? names.next() : Integer.toString(i-n+1);
                fields[1] = i < n ? "observed" : "synthetic";
                System.arraycopy(values,0,fields,2,times);
                table.printRecord(fields);
            }
            if (reader.readLine() != null) throw new IOException("Unexpected community rows");
        }
        Files.delete(classes);
        Files.delete(bin);
        m.put("versions_sha256", FollowupSupport.hash(dir.resolve("versions.tsv")));
        warnings.add("WARNING. Use one RNA library after Scrublet. Review engine.log and versions.tsv. Louvain can vary even with a seed. Keep partitions.tsv for replay.");
        if (times != 25 || seed != 0 || p != 1e-16 || voter != .3)
            warnings.add("WARNING. Custom settings differ from the R045 scripts. Check the manifest before comparing results.");
        return result;
    }

    private static String[] line(BufferedReader in, int length) throws IOException {
        String line = in.readLine();
        if (line == null) throw new IOException("Incomplete classifier output");
        String[] fields = line.split("\t",-1);
        if (fields.length != length) throw new IOException("Unexpected classifier dimensions");
        return fields;
    }

    private static String[] header(int length, String second) {
        int start = second == null ? 1 : 2;
        String[] result = new String[start + length];
        result[0] = "cell";
        if (second != null) result[1] = second;
        for (int i = 0; i < length; i++) result[i+start] = "iter" + (i+1);
        return result;
    }

    private static final class Community {
        int observed, synthetic;
        double logP;
        void evaluate(int real, int fake) throws IOException {
            // BoostClassifier calls logsf(k), the strict upper tail, using all cells including outliers.
            logP = HyperGeometric.cumulative(synthetic, fake, real, observed+synthetic, false, true);
            if (Double.isNaN(logP) || logP > 1e-10) throw new IOException("Invalid hypergeometric result");
        }
    }

    private static void check(double actual, String raw, String index) throws IOException {
        double expected = switch (raw) {
            case "nan" -> Double.NaN;
            case "-inf" -> Double.NEGATIVE_INFINITY;
            default -> number(raw,"provider value");
        };
        if (Double.compare(expected, actual) == 0) return;
        if (!Double.isFinite(expected) || !Double.isFinite(actual)
                || Math.abs(actual - expected) > 1e-9 * Math.max(1,Math.abs(expected)))
            throw new IOException("Native and provider scores differ for " + index + ". Check environment and threshold boundaries");
    }

    private static void score(Path file, Path dir, double p, double voter, boolean compare,
                              Map<String,Object> m, List<String> warnings) throws Exception {
        var observed = new LinkedHashMap<String,int[]>();
        var fake = new HashSet<String>();
        var groups = new ArrayList<Map<Integer,Community>>();
        int n;
        try (var t = open(file,"cell","kind")) {
            n = t.getHeaderNames().size()-2;
            if (n < 2 || n > 1000 || !t.getHeaderNames().equals(List.of(header(n,"kind"))))
                throw new IOException("Expected cell, kind and consecutive iter1 ... iterN columns with 2 to 1000 iterations");
            for (int j = 0; j < n; j++) groups.add(new HashMap<>());
            for (var row : t) {
                String id = identifier(field(row,"cell"));
                boolean synth = switch (field(row,"kind")) {
                    case "observed" -> false;
                    case "synthetic" -> true;
                    default -> throw new IOException("Use observed or synthetic under kind");
                };
                int[] values = new int[n];
                if (synth ? !fake.add(id) : observed.put(id,values) != null)
                    throw new IOException("Duplicate identifier within kind at row " + row.getRecordNumber());
                for (int j = 0; j < n; j++) {
                    int group = values[j] = Integer.parseInt(row.get(j+2));
                    if (group < -1) throw new IOException("Use community -1 for outliers or a nonnegative integer");
                    if (group != -1) {
                        var c = groups.get(j).computeIfAbsent(group,key -> new Community());
                        if (synth) c.synthetic++;
                        else c.observed++;
                    }
                }
            }
        }
        if (observed.isEmpty() || fake.isEmpty()) throw new IOException("Supply observed and synthetic assignments");
        for (var iteration : groups) for (var c : iteration.values()) c.evaluate(observed.size(),fake.size());
        int missing = 0, calls = 0, partial = 0;
        double threshold = Math.log(p);
        try (var direct = compare ? Files.newBufferedReader(dir.resolve("provider.tsv")) : null;
             var details = output(dir,"logp.tsv",header(n,null));
             var kept = output(dir,"retained.tsv","cell");
             var scores = output(dir,"calls.tsv","cell","valid","votes","voting_average","doublet_score","label")) {
            for (var item : observed.entrySet()) {
                String cell = item.getKey();
                var expected = compare ? line(direct, n+3) : null;
                int votes = 0, valid = 0;
                double sum = 0;
                Object[] values = new Object[n+1];
                values[0] = cell;
                for (int j = 0; j < n; j++) {
                    int group = item.getValue()[j];
                    double x = group < 0 ? Double.NaN : groups.get(j).get(group).logP;
                    if (compare) check(x, expected[j], cell);
                    values[j+1] = x;
                    if (Double.isFinite(x)) {
                        valid++;
                        if (x <= threshold) votes++;
                        sum += x;
                    }
                }
                details.printRecord(values);
                double score = -sum / valid, mean = (double) votes / valid;
                int label = mean >= voter ? 1 : 0;
                if (compare) {
                    check(score, expected[n], cell);
                    check(mean, expected[n+1], cell);
                    check(valid == 0 ? Double.NaN : label, expected[n+2], cell);
                }
                if (valid == 0) {
                    scores.printRecord(cell,0,0,"NA","NA","NA");
                    missing++;
                } else {
                    scores.printRecord(cell,valid,votes,mean,score,label);
                    if (label == 0) kept.printRecord(cell);
                    else calls++;
                    if (valid < n) partial++;
                }
            }
            if (compare && direct.readLine() != null) throw new IOException("Unexpected classifier scores");
        }
        if (compare) Files.delete(dir.resolve("provider.tsv"));
        if (missing + partial > 0) warnings.add("WARNING. Masked unassigned or nonfinite values. No call for " + missing
                + " cells. Partial calls for " + partial + " cells. Inspect calls.tsv before filtering.");
        m.put("iterations",n);
        m.put("observed",observed.size());
        m.put("synthetic_per_iteration",fake.size());
        m.put("called_doublets",calls);
        m.put("uncalled",missing);
        m.put("partially_masked",partial);
        m.put("scores_compared_to_provider",compare);
    }
}
