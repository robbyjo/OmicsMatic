package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Native inspection of the directed, copy-weighted human amplicon graph and its traversal records. */
final class AmpliconArchitectNative {
    private AmpliconArchitectNative() {}

    static final String HELP = """
            ampliconarchitect inspect [--graph AA_graph.txt] [--cycles AA_cycles.txt] --out NEW
            ampliconarchitect junction-overlap --graph AA_graph.txt --repeats MATCHED_BUILD.bed --out NEW""";

    static Set<String> options(String op) {
        return switch (op) {
            case "inspect" -> Set.of("graph", "cycles");
            case "junction-overlap" -> Set.of("graph", "repeats");
            default -> Set.of();
        };
    }

    static Map<String,Object> run(String op, Map<String,String> opts, Path products) throws IOException {
        Map<String,Object> summary = new LinkedHashMap<>();
        List<String> warnings = new ArrayList<>();
        if ("inspect".equals(op)) {
            if (!opts.containsKey("graph") && !opts.containsKey("cycles"))
                throw new IOException("Supply --graph or --cycles, or both outputs from one amplicon.");
            if (opts.containsKey("graph"))
                inspectGraph(readGraph(Path.of(FollowupSupport.required(opts,"graph"))), products, summary);
            if (opts.containsKey("cycles"))
                AmpliconArchitectNativeWalks.write(Path.of(FollowupSupport.required(opts,"cycles")), products, summary, warnings);
        } else if ("junction-overlap".equals(op)) {
            Graph graph = readGraph(Path.of(FollowupSupport.required(opts,"graph")));
            AmpliconArchitectNativeOverlap.write(graph, Path.of(FollowupSupport.required(opts,"repeats")), products, summary, warnings);
        } else {
            throw new IOException("Unknown native AmpliconArchitect operation " + op);
        }
        try (BufferedWriter out = Files.newBufferedWriter(products.resolve("summary.tsv"))) {
            out.write("metric\tvalue\n");
            for (var entry : summary.entrySet()) row(out, entry.getKey(), entry.getValue());
        }
        summary.put("warnings", warnings);
        return summary;
    }

    record Vertex(String chrom, long pos, char strand) {}
    record Edge(String type, Vertex from, Vertex to, String copies, String first, String second, String third) {
        String orientation() {
            if (from.pos == -1 || to.pos == -1) return "source";
            if (!from.chrom.equals(to.chrom)) return "discordant";
            Vertex left = from.pos <= to.pos ? from : to;
            Vertex right = left == from ? to : from;
            if (left.strand == right.strand) return left.strand == '+' ? "forward" : "reverse";
            if (left.pos == right.pos || left.strand == '-') return "everted";
            return right.pos - left.pos == 1 ? "concordant" : "discordant";
        }
    }
    record Graph(List<Edge> sequences, List<Edge> junctions) {}

    private static Graph readGraph(Path path) throws IOException {
        List<Edge> seq = new ArrayList<>();
        List<Edge> junctions = new ArrayList<>();
        try (BufferedReader reader = FollowupSupport.textReader(path)) {
            int row = 0;
            for (String raw; (raw = reader.readLine()) != null;) {
                row++;
                String line = raw.stripLeading();
                if (line.isBlank() || line.startsWith("#") || line.startsWith("SequenceEdge:") || line.startsWith("BreakpointEdge:"))
                    continue;
                String[] f = line.indexOf('\t') >= 0 ? line.split("\t", -1) : line.split("\\s+");
                String type = f[0], loc = path + ":" + row;
                if ("sequence".equals(type)) {
                    if (f.length < 4) throw new IOException("Incomplete sequence edge at " + loc);
                    Vertex a = vertex(f[1],loc), b = vertex(f[2],loc);
                    if (a.pos < 0 || b.pos < 0 || !a.chrom.equals(b.chrom) || a.strand == b.strand ||
                            (a.strand == '-' ? a.pos > b.pos : a.pos < b.pos))
                        throw new IOException("Expected an oriented genomic sequence interval at " + loc);
                    seq.add(edge(type, a, b, f, 3, loc));
                } else if (Set.of("concordant","discordant","breakpoint","source").contains(type)) {
                    if (f.length < 3) throw new IOException("Incomplete breakpoint edge at " + loc);
                    String[] ends = f[1].split("->", -1);
                    if (ends.length != 2) throw new IOException("Expected two vertices separated by -> at " + loc);
                    Vertex a = vertex(ends[0],loc), b = vertex(ends[1],loc);
                    Edge e = edge(type,a,b,f,2,loc);
                    if ("concordant".equals(type) && !"concordant".equals(e.orientation()))
                        throw new IOException("A concordant adjacency must join facing successive bases at " + loc);
                    junctions.add(e);
                } else {
                    throw new IOException("Unrecognized graph record " + type + " at " + loc + ". Supply the original AA graph text.");
                }
            }
        }
        if (seq.isEmpty() && junctions.isEmpty()) throw new IOException("No sequence or breakpoint records in " + path);
        return new Graph(seq,junctions);
    }

    private static Edge edge(String type, Vertex a, Vertex b, String[] fields, int index, String loc) throws IOException {
        finite(fields[index],loc);
        return new Edge(type, a, b, fields[index], field(fields,index + 1), field(fields,index + 2), field(fields,index + 3));
    }

    private static String field(String[] fields, int index) { return index < fields.length ? fields[index] : ""; }

    private static Vertex vertex(String text, String loc) throws IOException {
        int colon = text.lastIndexOf(':');
        if (colon < 1 || colon + 2 >= text.length()) throw new IOException("Invalid oriented vertex at " + loc);
        char strand = text.charAt(text.length() - 1);
        long pos = number(text.substring(colon + 1,text.length() - 1), loc);
        if ((strand != '+' && strand != '-') || pos < -1) throw new IOException("Invalid oriented vertex " + text + " at " + loc);
        return new Vertex(text.substring(0,colon),pos,strand);
    }

    static long number(String s, String loc) throws IOException {
        try { return Long.parseLong(s); }
        catch (NumberFormatException e) { throw new IOException("Invalid integer " + s + " at " + loc, e); }
    }

    static double finite(String s, String loc) throws IOException {
        try {
            double value = Double.parseDouble(s);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) { /* Include the source location in the diagnostic. */ }
        throw new IOException("Invalid finite copy count " + s + " at " + loc);
    }

    static void row(BufferedWriter out, Object... fields) throws IOException {
        for (int i=0; i<fields.length; i++) {
            if (i>0) out.write('\t');
            out.write(fields[i].toString());
        }
        out.write('\n');
    }

    private static void inspectGraph(Graph g, Path products, Map<String,Object> summary) throws IOException {
        long amplified = 0, denominator = 0;
        double weightedCopies = 0;
        try (BufferedWriter seq = Files.newBufferedWriter(products.resolve("sequence-edges.tsv"));
             BufferedWriter adj = Files.newBufferedWriter(products.resolve("breakpoint-edges.tsv"))) {
            seq.write("sequence_id\tchrom\tfrom_pos\tto_pos\tfrom_strand\tto_strand\tcopy_count\taverage_coverage\treported_size\treads_mapped\tinclusive_bases\n");
            int id = 0;
            for (Edge e : g.sequences) {
                long width = Math.abs(e.to.pos - e.from.pos);
                row(seq,++id,e.from.chrom,e.from.pos,e.to.pos,e.from.strand,e.to.strand,e.copies,e.first,e.second,e.third,width + 1);
                double copies = Double.parseDouble(e.copies);
                if (copies >= 2.5) {
                    amplified += width;
                    denominator += width + 1;
                    weightedCopies += copies * width;
                }
            }
            adj.write("edge_id\ttype\tfrom_chrom\tfrom_pos\tfrom_strand\tto_chrom\tto_pos\tto_strand\tcopy_count\tread_pairs\thomology_size\thomology_sequence\torientation_class\n");
            id = 0;
            for (Edge e : g.junctions) {
                row(adj,++id,e.type,e.from.chrom,e.from.pos,e.from.strand,e.to.chrom,e.to.pos,e.to.strand,
                        e.copies,e.first,e.second,e.third,e.orientation());
            }
        }
        summary.put("sequence_edges", g.sequences.size());
        summary.put("breakpoint_edges", g.junctions.size());
        summary.put("AmplifiedIntervalSize", amplified);
        summary.put("AverageAmplifiedCopyCount", denominator == 0 ? 2.0 : weightedCopies / denominator);
    }
}
