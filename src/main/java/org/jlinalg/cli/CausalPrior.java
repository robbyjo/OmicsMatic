/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.CausalFitCli.node;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** LIANA+ directed prior preparation. The R046 profile follows PanGIAtlas cells 8–21. */
final class CausalPrior {
    private static final String PPI_SHA = "73e89d024034d8bab3ec7a6f58f6bc290c11f63d5b50d9122dcbe41e20abe16c";
    private static final String NOTEBOOK_SHA = "d4c610033d2708582ad457aee6d911daf29b2fa36e5218c625974f653238ec9c";
    private static final Pattern FACTORS = Pattern.compile("STAT|NFKB|REL");
    private final Map<String,String> options;
    private final Map<String,Object> manifest;
    private final List<String> warnings;
    private final Path directory;
    private final Map<String,Pin> pins = new LinkedHashMap<>();
    private final Map<String,Long> counts = new LinkedHashMap<>();
    private final Set<String> vertices = new LinkedHashSet<>();
    private final List<Edge> prior = new ArrayList<>();
    private final Map<String,Double> inputs = new LinkedHashMap<>(), outputs = new LinkedHashMap<>();
    private record Edge(String source, int mor, String target) {}
    private record Pair(String source, String target) {}

    private CausalPrior(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> messages) {
        options = opts;
        directory = dir;
        manifest = meta;
        warnings = messages;
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                Set.of("network","inputs","outputs","profile","activities","weights","expression",
                        "genes","cells","target","out"));
        // Hash files only within the analysis so unreadable inputs still produce a skip report.
        return VariantScoreAnalysis.execute("causal-fit","prepare",
                Map.of("out",FollowupSupport.required(opts,"out")), out, err, (dir,meta,messages) -> {
                    meta.put("options",opts);
                    try {
                        new CausalPrior(opts,dir,meta,messages).prepare();
                    } catch (AccessDeniedException ex) {
                        throw new VariantScoreAnalysis.Unavailable("Restore read access to " + ex.getFile());
                    }
                });
    }

    private Path read(String key) throws IOException {
        Pin p = input(options,key);
        pins.put(key,p);
        manifest.put(key + "_sha256",p.sha256());
        return p.path();
    }

    /** Also accept the anonymous first column written by pandas DataFrame.to_csv. */
    static CSVParser table(Path file, String... columns) throws IOException {
        String name = file.getFileName().toString().toLowerCase(Locale.ROOT);
        CSVFormat format = name.endsWith(".csv") || name.endsWith(".csv.gz") ? CSVFormat.DEFAULT : CSVFormat.TDF;
        var parser = format.builder().setHeader().setSkipHeaderRecord(true).setAllowMissingColumnNames(true)
                .setIgnoreSurroundingSpaces(false).get().parse(FollowupSupport.textReader(file));
        var names = parser.getHeaderNames();
        if (new HashSet<>(names).size() != names.size() || !names.containsAll(List.of(columns))
                || names.stream().skip(1).anyMatch(String::isBlank)) {
            parser.close();
            throw new IOException("Check unique headers including " + Arrays.toString(columns) + " in " + file);
        }
        return parser;
    }

    private void network(boolean atlas) throws IOException {
        List<Edge> rows = new ArrayList<>();
        try (var f = table(read("network"),"source","mor","target")) {
            for (var row : f) {
                double sign = number(field(row,"mor"),"mor");
                if (Math.abs(sign) != 1) throw new IOException("Expected +1 or -1 for mor");
                rows.add(new Edge(node(field(row,"source")), (int)sign, node(field(row,"target"))));
            }
        }
        if (rows.isEmpty()) throw new IOException("Supply a nonempty prior network");
        count("network_rows",rows.size());
        if (atlas) {
            if (!pins.get("network").sha256().equals(PPI_SHA))
                warnings.add("The network differs from the R046 CSV. Check its version and row contents before comparison.");
            rows.sort(Comparator.comparing(Edge::source).thenComparing(Edge::target).thenComparingInt(Edge::mor));
            for (String ligand : List.of("TFF2","TFF3")) rows.add(new Edge(ligand,1,"CXCR4"));
        }
        count("added_rows",atlas ? 2 : 0);
        var signs = new HashMap<Pair,Integer>();
        int loops = 0, duplicates = 0;
        for (Edge e : rows) {
            if (e.source.equals(e.target)) { loops++; continue; }
            Integer previous = signs.putIfAbsent(new Pair(e.source,e.target),e.mor);
            if (previous != null) {
                if (previous != e.mor)
                    throw new IOException("Resolve opposing signs for " + e.source + " to " + e.target
                            + " before pruning. CORNETO can collapse directed endpoints");
                duplicates++;
                continue;
            }
            vertices.add(e.source);
            vertices.add(e.target);
            prior.add(e);
        }
        count("self_links",loops);
        count("duplicates",duplicates);
        count("prior_nodes",vertices.size());
        count("prior_edges",prior.size());
        if (loops + duplicates > 0)
            warnings.add("Removed " + loops + " self-links and " + duplicates + " repeated signed links. Review summary.tsv.");
    }

    private static double score(String raw) throws IOException {
        double value = number(raw,"signed score");
        if (value == 0) throw new IOException("Use nonzero signed scores for causal-fit run");
        return value;
    }

    private void measurements(String key, Map<String,Double> values) throws IOException {
        try (var file = table(read(key),"node","score")) {
            for (var r : file) {
                String gene = node(field(r,"node"));
                if (values.put(gene,score(field(r,"score"))) != null)
                    throw new IOException("Duplicate measured node in " + key);
            }
        }
    }

    private void atlasScores() throws IOException {
        if (options.containsKey("inputs") || options.containsKey("outputs"))
            throw new IOException("Use profile network for custom input and output scores");
        manifest.put("notebook_sha256",NOTEBOOK_SHA);
        inputs.put("TFF3",1.0);
        if (!options.containsKey("activities")) {
            // Observations printed in the public cell 20 output. Preserve dictionary order.
            outputs.put("NFKB",2.5713763);
            outputs.put("NFKB1",4.9771967);
            outputs.put("NFKB2",6.6799808);
            outputs.put("NFKBIB",6.6496806);
            outputs.put("REL",4.339127);
            outputs.put("RELA",6.7939353);
            outputs.put("RELB",4.6223397);
            outputs.put("STAT2",4.6996174);
            outputs.put("STAT3",3.9144397);
            outputs.put("STAT5A",3.3452911);
            outputs.put("STAT6",3.1137955);
            manifest.put("output_scores","PanGIAtlas cell 20, printed precision");
            warnings.add("Using the 11 printed R046 scores. Supply --activities for the original precision.");
            return;
        }
        manifest.put("output_scores","Monocyte FDR <= 0.05, case-sensitive STAT|NFKB|REL");
        int rows = 0, selected = 0;
        try (var file = table(read("activities"),"cell_type","tf","activity","fdr")) {
            for (var r : file) {
                rows++;
                if (!field(r,"cell_type").equals("Monocyte")) continue;
                double fdr = number(field(r,"fdr"),"fdr");
                if (fdr < 0 || fdr > 1) throw new IOException("Expected FDR in [0,1]");
                String tf = field(r,"tf");
                if (fdr > .05 || !FACTORS.matcher(tf).find()) continue;
                outputs.put(node(tf),score(field(r,"activity")));
                selected++;
            }
        }
        count("activity_rows",rows);
        count("selected_activities",selected);
        if (selected > outputs.size())
            warnings.add("Repeated selected TFs. As in the notebook dictionary, the final score for each TF wins.");
    }

    private Set<String> reach(Set<String> seeds, boolean reverse) {
        var next = new HashMap<String,List<String>>();
        for (Edge e : prior) {
            String from = reverse ? e.target : e.source;
            next.computeIfAbsent(from,k -> new ArrayList<>()).add(reverse ? e.source : e.target);
        }
        var seen = new HashSet<String>();
        var queue = new ArrayDeque<String>();
        for (String s : seeds) if (vertices.contains(s) && seen.add(s)) queue.add(s);
        while (!queue.isEmpty()) {
            for (String v : next.getOrDefault(queue.remove(),List.of())) if (seen.add(v)) queue.add(v);
        }
        return seen;
    }

    private void count(String name, long number) { counts.put(name,number); }

    private void scores(VariantScoreAnalysis.TableWriter report, String role, Map<String,Double> values,
                        Set<String> keep) throws IOException {
        int present = 0, retained = 0;
        try (var table = output(directory,role + "s.tsv","node","score")) {
            for (var entry : values.entrySet()) {
                String name = entry.getKey();
                if (vertices.contains(name)) present++;
                String status = !vertices.contains(name) ? "absent" : keep.contains(name) ? "retained" : "unreachable";
                report.printRecord(role,name,entry.getValue(),status);
                if (keep.contains(name)) {
                    table.printRecord(name,entry.getValue());
                    retained++;
                } else warnings.add("Omitted " + role + " " + name + " (" + status + "). Check IDs and link direction.");
            }
        }
        count(role + "s",values.size());
        count("present_" + role + "s",present);
        count("retained_" + role + "s",retained);
    }

    private void prepare() throws IOException {
        String profile = FollowupSupport.required(options,"profile");
        if (!Set.of("network","r046").contains(profile)) throw new IOException("Choose network or r046");
        boolean atlas = profile.equals("r046");
        network(atlas);
        if (atlas) atlasScores();
        else {
            if (options.containsKey("activities")) throw new IOException("Use --activities with profile r046 only");
            measurements("inputs",inputs);
            measurements("outputs",outputs);
        }
        if (inputs.isEmpty() || outputs.isEmpty() || !Collections.disjoint(inputs.keySet(), outputs.keySet()))
            throw new IOException("Use nonempty disjoint sets of measured inputs and outputs");
        Set<String> forward = reach(inputs.keySet(),false), reverse = reach(outputs.keySet(),true);
        var keep = new LinkedHashSet<>(vertices);
        keep.retainAll(forward);
        keep.retainAll(reverse);
        count("forward",forward.size());
        count("reverse",reverse.size());
        count("retained_nodes",keep.size());
        if (keep.isEmpty()) throw new IOException("No directed input-to-output path. Check node IDs and edge orientation");
        try (var report = output(directory,"measurements.tsv","role","node","score","status")) {
            scores(report,"input",inputs,keep);
            scores(report,"output",outputs,keep);
        }
        int retained = 0;
        try (var all = output(directory,"network.tsv","source","mor","target");
             var pruned = output(directory,"retained.tsv","source","mor","target")) {
            for (Edge e : prior) {
                all.printRecord(e.source,e.mor,e.target);
                if (keep.contains(e.source) && keep.contains(e.target)) {
                    pruned.printRecord(e.source,e.mor,e.target);
                    retained++;
                }
            }
        }
        count("retained_edges",retained);
        Map<String,Path> weightFiles = new HashMap<>();
        for (String key : List.of("weights","expression","cells","genes"))
            if (options.containsKey(key)) weightFiles.put(key,read(key));
        var weights = CausalWeights.read(weightFiles,options.get("target"),atlas,counts,warnings);
        if (!weights.isEmpty()) {
            try (var table = output(directory,"weights.tsv","node","weight")) {
                for (var w : weights.entrySet()) table.printRecord(w.getKey(),w.getValue());
            }
        }
        int missing = 0;
        try (var table = output(directory,"nodes.tsv","node","forward","reverse","retained","weight","penalty")) {
            for (String n : vertices) {
                boolean measured = inputs.containsKey(n) || outputs.containsKey(n);
                Double w = weights.get(n);
                String penalty = "";
                if (keep.contains(n) && !weights.isEmpty()) {
                    penalty = measured ? "0" : w == null ? "10" : w < .1 ? "1" : "0.1";
                    if (!measured && w == null) missing++;
                }
                table.printRecord(n,forward.contains(n),reverse.contains(n),keep.contains(n),w == null ? "" : w,penalty);
            }
        }
        if (weights.isEmpty())
            warnings.add("Fit skipped. Supply --weights or matched expression data. No missing weight table was imputed.");
        else {
            count("missing_intermediate_weights",missing);
            if (missing > 0) warnings.add(missing + " retained intermediates lack weights. LIANA+ assigns penalty 10.");
        }
        warnings.add("Preparation only. Use the full network.tsv for causal-fit run. Select a solver explicitly. "
                + "Gurobi requires your own license. No solver ran here.");
        count("weight_rows",weights.size());
        manifest.put("summary",counts);
        try (var table = output(directory,"summary.tsv","metric","value")) {
            for (var entry : counts.entrySet()) table.printRecord(entry.getKey(),entry.getValue());
        }
        for (Pin pin : pins.values()) pin.check();
    }
}
