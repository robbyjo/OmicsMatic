/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R046. Post-fit graph aggregation and CORNETO 0.9.1a5 CARNIVAL plot semantics. */
final class CornetoCli {
    private CornetoCli() {}

    private static final String HELP = """
            corneto graph --input FILE --profile network|study|seeds --out NEW
            corneto plot --input FILE --profile network|study|seeds --dot EXE --out NEW [--timeout 300]
              Post-fit graphs only. Input is TSV, or CSV with .csv or .csv.gz extension.
              Columns: source, target, edge_pred_val, target_pred_val, source_pred_val,
              source_type, target_type, edge_type. Study adds occurrence. Seeds adds seed (0..99).
              Network preserves the supplied rows. Study and seeds copy TFF3 rows to TFF2.
              Graph writes DOT and tables. Plot also runs Graphviz dot for SVG and PDF.
              SKIP3 restore missing data or renderer. FAIL2 inspect input, profile or renderer errors.
              See docs/literature/corneto.md for filtering, sign and occurrence conventions.""";
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println(HELP);
            return 0;
        }
        try {
            boolean plot = args[0].equals("plot");
            if (!plot && !args[0].equals("graph")) throw new IOException("Choose graph or plot");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), plot ?
                    Set.of("input","profile","dot","timeout","out") : Set.of("input","profile","out"));
            return VariantScoreAnalysis.execute("corneto", args[0], opts, out, err, (dir, m, w) -> {
                String profile = FollowupSupport.required(opts, "profile");
                if (!Set.of("network","study","seeds").contains(profile))
                    throw new IOException("Choose network, study or seeds");
                Pin input = input(opts, "input");
                m.put("input_sha256", input.sha256());
                m.put("corneto_plot_version", "0.9.1a5");
                m.put("profile", profile);
                var rows = read(input.path(), profile, m, w);
                write(rows, dir, m, w);
                if (plot) render(dir, opts, m, w);
                input.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". Check corneto --help.");
            return 2;
        }
    }

    private static final List<String> COLUMNS = List.of("source","target","edge_pred_val",
            "target_pred_val","source_pred_val","source_type","target_type","edge_type");
    private static final Set<String> MISSING = Set.of("", "#N/A", "#N/A N/A", "#NA", "-1.#IND",
            "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA", "NULL",
            "NaN", "None", "n/a", "nan", "null");
    private static final Pattern LABEL = Pattern.compile("[A-Za-z0-9_.+() /-]+");
    private static String id(CSVRecord r, String key) throws IOException {
        String x = field(r,key);
        if (!x.equals(x.strip()) || !LABEL.matcher(x).matches())
            throw new IOException("Use plain identifiers without ports or markup for " + key +
                    " at row " + r.getRecordNumber());
        return x;
    }
    private static double value(CSVRecord row, String key) throws IOException {
        double x = number(field(row,key),key);
        return x == 0 ? 0 : x;
    }

    record Node(String name, String type, double sign) {}
    record Link(Node from, Node to, double prediction, double type) {}
    record Row(Link link, Double occurrence) {}
    private static final Comparator<Link> ORDER = Comparator
            .comparing((Link e) -> e.from.name).thenComparing(e -> e.to.name)
            .thenComparingDouble(Link::prediction).thenComparingDouble(e -> e.to.sign)
            .thenComparingDouble(e -> e.from.sign).thenComparing(e -> e.from.type)
            .thenComparing(e -> e.to.type).thenComparingDouble(Link::type);

    private static List<Row> read(Path path, String profile, Map<String,Object> m,
                                  List<String> warnings) throws IOException {
        boolean seeds = profile.equals("seeds"), study = profile.equals("study");
        var counts = new TreeMap<Link,Integer>(ORDER);
        var seen = new BitSet(100);
        var rows = new ArrayList<Row>();
        int missing = 0, excluded = 0, total = 0;
        String file = path.getFileName().toString().toLowerCase(Locale.ROOT);
        var format = file.matches(".*\\.csv(\\.gz)?") ? CSVFormat.DEFAULT : CSVFormat.TDF;
        try (var in = format.builder().setHeader().setSkipHeaderRecord(true)
                .setAllowMissingColumnNames(true).setIgnoreSurroundingSpaces(false)
                .get().parse(FollowupSupport.textReader(path))) {
            var headers = in.getHeaderNames();
            if (!headers.containsAll(COLUMNS) || new HashSet<>(headers).size()!=headers.size()
                    || (headers.contains("") && !headers.get(0).isEmpty())
                    || (seeds && !headers.contains("seed")) || (study && !headers.contains("occurrence")))
                throw new IOException("Check unique column headers and required fields for " + profile);
            for (var r : in) {
                total++;
                if (!r.isConsistent()) throw new IOException("Wrong field count at row " + r.getRecordNumber());
                if (seeds) {
                    int seed = Integer.parseInt(field(r,"seed"));
                    if (seed < 0 || seed > 99) throw new IOException("Seed must be in 0..99");
                    seen.set(seed);
                    if (r.get("source").contains("_") || r.get("target").contains("_")) {
                        excluded++;
                        continue;
                    }
                }
                if ((seeds ? COLUMNS.stream().map(r::get) : r.toList().stream()).anyMatch(MISSING::contains)) {
                    missing++;
                    continue;
                }
                var a = new Node(id(r,"source"),id(r,"source_type"),value(r,"source_pred_val"));
                var b = new Node(id(r,"target"),id(r,"target_type"),value(r,"target_pred_val"));
                var link = new Link(a,b,value(r,"edge_pred_val"),value(r,"edge_type"));
                if (seeds) counts.merge(link,1,Integer::sum);
                else {
                    Double occ = headers.contains("occurrence") ? value(r,"occurrence") : null;
                    if (occ != null && occ < 0) throw new IOException("Negative occurrence");
                    rows.add(new Row(link,occ));
                }
            }
        }
        if (seeds) {
            if (seen.cardinality()!=100) throw new IOException("Provide all 100 seed tables (0..99) before filtering");
            counts.forEach((link,count) -> rows.add(new Row(link,count/100.0)));
            m.put("seeds",100);
            m.put("excluded_underscore_rows", excluded);
            if (excluded>0) warnings.add("Study filter excluded " + excluded + " rows with '_' in either endpoint.");
        }
        if (rows.stream().anyMatch(r -> r.occurrence != null && r.occurrence > 1))
            warnings.add("Occurrence above one. Check duplicate rows within each seed. Counts include repeated rows.");
        m.put("input_rows", total);
        m.put("missing_rows", missing);
        if (missing>0) warnings.add("Dropped " + missing + " rows with missing fields. Review missing tokens.");
        int before = rows.size();
        if (study || seeds) {
            for (int i=0; i<before; i++) {
                Row r = rows.get(i);
                Link e = r.link;
                if (e.from.name.equals("TFF3"))
                    rows.add(new Row(new Link(new Node("TFF2", e.from.type, e.from.sign),
                            e.to, e.prediction, e.type), r.occurrence));
            }
            if (rows.size()!=before) warnings.add("R046 display convention copied " + (rows.size()-before)
                    + " TFF3 source rows to TFF2. Treat those copies separately from estimated edges.");
        }
        m.put("copied_rows",rows.size()-before);
        return rows;
    }

    private static final Pattern SIMPLE = Pattern.compile("[a-zA-Z_][a-zA-Z0-9_]*|-?(?:\\.[0-9]+|[0-9]+(?:\\.[0-9]*)?)");
    private static final Set<String> KEYWORDS = Set.of("node","edge","graph","digraph","subgraph","strict");
    private static String quote(String name) {
        return SIMPLE.matcher(name).matches() && !KEYWORDS.contains(name.toLowerCase(Locale.ROOT))
                ? name : "\"" + name + "\"";
    }
    static String node(Node n) {
        String shape = switch (n.type) {
            case "input" -> "invtriangle";
            case "input_ligand" -> "plaintext";
            case "output" -> "square";
            default -> "circle";
        };
        String colors = n.sign > 0 ? "color=red fillcolor=lightcoral penwidth=2 " :
                n.sign < 0 ? "color=blue fillcolor=azure2 penwidth=2 " : "";
        return "\t" + quote(n.name) + " [" + colors + "shape=" + shape + (n.sign==0 ? "" : " style=filled") + "]\n";
    }
    static String edge(Link e) {
        // The Python plot uses int() for edges and unrounded signs for nodes.
        int type = (int)e.type, pred = (int)e.prediction;
        return "\t" + quote(e.from.name) + " -> " + quote(e.to.name) +
                " [arrowhead=" + (type<0 ? "tee" : "normal") +
                (pred<0 ? " color=blue" : pred>0 ? " color=red" : "") +
                (type==0 ? "" : " penwidth=2") + "]\n";
    }
    static boolean visible(Link e) {
        return !e.from.name.startsWith("_") && !e.to.name.startsWith("_") &&
                (e.from.type.equals("input_ligand") || (e.from.sign!=0 && e.to.sign!=0));
    }

    private static void write(List<Row> rows, Path dir, Map<String,Object> m,
                              List<String> warnings) throws IOException {
        var exportNodes = new LinkedHashSet<Node>();
        var drawn = new HashMap<String,Node>();
        int lines = 0, zero = 0, dummy = 0;
        boolean mixed = false;
        try (var dot = Files.newBufferedWriter(dir.resolve("network.dot"));
             var table = CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve("network.tsv")));
             var nodes = CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve("nodes.tsv")));
             var edges = CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve("edges.tsv")))) {
            dot.write("digraph {\n\tnode [fixedsize=true]\n");
            var head = new ArrayList<>(COLUMNS);
            head.add("occurrence");
            head.add("drawn");
            table.printRecord(head);
            nodes.printRecord("node","type","sign");
            edges.printRecord("source","target","edge_pred_val","occurrence");
            var targets = new LinkedHashSet<Node>();
            for (var r : rows) {
                var e = r.link;
                var a = e.from;
                var b = e.to;
                table.printRecord(a.name,b.name,e.prediction,b.sign,a.sign,a.type,b.type,e.type,r.occurrence,visible(e));
                if (a.name.startsWith("_") || b.name.startsWith("_")) {
                    dummy++;
                    continue;
                }
                // Notebook cell 34 exports non-dummy rows before CORNETO's sign filter.
                exportNodes.add(a);
                targets.add(b);
                edges.printRecord(a.name,b.name,e.prediction,r.occurrence);
                if (!visible(e)) {
                    zero++;
                    continue;
                }
                for (Node n : List.of(a,b)) {
                    Node prior = drawn.put(n.name,n);
                    if (prior!=null && !prior.equals(n)) mixed = true;
                    dot.write(node(n));
                }
                dot.write(edge(e));
                lines++;
            }
            dot.write("}\n");
            exportNodes.addAll(targets);
            for (var n : exportNodes) nodes.printRecord(n.name,n.type,n.sign);
        }
        if (lines==0) throw new IOException("No drawable edges. Check missing fields, dummy nodes and zero signs");
        if (dummy+zero>0) warnings.add("Plot omitted " + dummy + " dummy and " + zero +
                " zero-sign edges. The edge table retains non-dummy zero rows as in the notebook.");
        if (mixed) warnings.add("Repeated node names with different signs or types. Review network.tsv. " +
                "Graphviz applies later attributes in row order.");
        m.put("drawn_edges",lines);
        m.put("drawn_nodes",drawn.size());
        m.put("undrawn_zero_rows",zero);
        m.put("dummy_rows",dummy);
        m.put("dot_sha256",FollowupSupport.hash(dir.resolve("network.dot")));
    }

    private static void render(Path dir, Map<String,String> opts, Map<String,Object> m,
                               List<String> warnings) throws Exception {
        Pin dot = input(opts,"dot");
        m.put("dot_executable_sha256",dot.sha256());
        int seconds = FollowupSupport.integer(opts,"timeout",300,1,86400);
        for (var fmt : List.of("svg","pdf")) {
            Path log = dir.resolve(fmt+".log");
            String output = "network."+fmt;
            int code = process(List.of(dot.path().toString(),"-T"+fmt,"-o",output,"network.dot"),log,dir,seconds);
            Path path = dir.resolve(output);
            if (code!=0 || !Files.isRegularFile(path))
                throw new IOException("Graphviz "+fmt+" failed. Check dot and format plugins. "+diagnostic(log));
            try (var stream = Files.newInputStream(path)) {
                String head = new String(stream.readNBytes(4096),java.nio.charset.StandardCharsets.ISO_8859_1);
                if (fmt.equals("svg") ? !head.contains("<svg") : !head.startsWith("%PDF-"))
                    throw new IOException("Invalid Graphviz "+fmt+" output");
            }
            m.put(fmt+"_sha256",FollowupSupport.hash(path));
            if (Files.size(log)>0)
                warnings.add("Graphviz wrote diagnostics. Check " + fmt +
                        ".log and inspect label fit on fixed-size nodes. " + diagnostic(log));
        }
        dot.check();
    }
}
