/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;

/** Stream position-sorted inputs and retain only one genomic position's active test families. */
final class RemetaHtp {
    private static final String HEADER = "Name\tChr\tPos\tRef\tAlt\tTrait\tCohort\tModel\tEffect\tLCI_Effect"
            + "\tUCI_Effect\tPval\tAAF\tNum_Cases\tCases_Ref\tCases_Het\tCases_Alt\tNum_Controls"
            + "\tControls_Ref\tControls_Het\tControls_Alt\tInfo";
    private enum Family { ACATV, BURDEN, SKATO, SBAT }
    private record Gene(String name, String trait, String cohort) {}
    private record Position(int chromosome, int base) implements Comparable<Position> {
        static Position of(String[] row) throws IOException {
            try {
                int chr = switch (row[1]) {
                    case "X" -> 23;
                    case "Y" -> 24;
                    case "MT" -> 25;
                    default -> Integer.parseInt(row[1]);
                };
                int pos = Integer.parseInt(row[2]);
                if (chr >= 1 && chr <= 25 && pos > 0) return new Position(chr,pos);
            } catch (NumberFormatException ignored) {}
            throw new IOException("Invalid Chr or Pos for " + row[0]);
        }
        @Override public int compareTo(Position other) {
            int c = Integer.compare(chromosome,other.chromosome);
            return c == 0 ? Integer.compare(base,other.base) : c;
        }
    }

    private static final class Input {
        final BufferedReader reader;
        final Path file;
        final int order;
        long line = 1;
        Position pos;
        String[] fields;
        String raw;

        Input(Path file, BufferedReader reader, int order) throws IOException {
            this.file = file;
            this.reader = reader;
            this.order = order;
            String header = reader.readLine();
            if (!HEADER.equals(header) && !("#"+HEADER).equals(header))
                throw new IOException("Expected tab-separated HTPv4 header in " + file);
        }

        boolean advance() throws IOException {
            raw = reader.readLine();
            if (raw == null) return false;
            line++;
            fields = raw.split("\t",-1);
            if (fields.length != 22) throw new IOException("Expected 22 columns in " + file + " line " + line);
            for (int i = 0; i < 8; i++)
                if (fields[i].isBlank()) throw new IOException("Blank HTP identity in " + file + " line " + line);
            Position next = Position.of(fields);
            if (pos != null && next.compareTo(pos) < 0)
                throw new IOException("Sort " + file + " by chromosome and position. Check line " + line);
            pos = next;
            return true;
        }
    }

    private static final class Bucket {
        final EnumMap<Family,List<Double>> tests = new EnumMap<>(Family.class);
        void add(Family family, double logP) {
            tests.computeIfAbsent(family,k -> new ArrayList<>()).add(logP);
        }
    }

    private final Map<String,List<String>> masks = new LinkedHashMap<>();
    private final Set<String> groups = new LinkedHashSet<>();
    private final Map<Family,String> models = new EnumMap<>(Family.class);
    private final Map<String,String> sbat = new HashMap<>();
    private final Map<Gene,Map<String,Bucket>> active = new LinkedHashMap<>();
    private final Map<Gene,Map<Family,String>> origins = new HashMap<>();
    private final Map<Gene,Position> positions = new HashMap<>();
    private long inputRows, retained, unused, skipped, omnibus, familyTests, tail;
    private String chromosome;

    private RemetaHtp(Map<String,String> opts, Path definition) throws IOException {
        models.put(Family.ACATV,opts.getOrDefault("acatv-model","REMETA-ACATV-META"));
        models.put(Family.BURDEN,opts.getOrDefault("burden-model","REMETA-BURDEN-META"));
        models.put(Family.SKATO,opts.getOrDefault("skato-model","REMETA-SKATO-ACAT-META"));
        models.put(Family.SBAT,"BURDEN-SBAT-META");
        if (new HashSet<>(models.values()).size() != models.size())
            throw new IOException("Use distinct HTP model names");
        boolean include = PhmTables.flag(opts,"include-sbat",false);
        try (var reader = FollowupSupport.textReader(definition)) {
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = line.strip().split("\\s+");
                if (row.length != 2 || !groups.add(row[0]))
                    throw new IOException("Use unique group names followed by comma-separated masks in " + definition);
                var unique = new HashSet<String>();
                for (String mask : row[1].split(",",-1)) {
                    if (mask.isBlank() || mask.contains(".") || !unique.add(mask))
                        throw new IOException("Invalid or duplicate mask in group " + row[0]);
                    masks.computeIfAbsent(mask,k -> new ArrayList<>()).add(row[0]);
                }
                if (include) for (String sign : List.of("POS","NEG")) {
                    String base = "ADD-WGR-BURDEN-SBAT_" + sign + "_" + row[0];
                    for (String model : List.of(base,base+"-META"))
                        if (sbat.putIfAbsent(model,row[0]) != null) throw new IOException("Ambiguous SBAT group suffix");
                }
            }
        }
        if (groups.isEmpty()) throw new IOException("Empty GENE_P definition");
    }

    static void merge(Map<String,String> opts, int count, Path dir, TableWriter table, Map<String,Object> manifest,
                      List<String> warnings) throws IOException {
        var definition = PhmTables.input(opts,"genep-def");
        var job = new RemetaHtp(opts,definition.path());
        var pins = new ArrayList<Impute5Original.Pin>();
        for (int i = 1; i <= count; i++) {
            var pin = PhmTables.input(opts,"htp"+i);
            for (var other : pins) if (Files.isSameFile(other.path(),pin.path()))
                throw new IOException("Repeated HTP file " + pin.path());
            pins.add(pin);
        }
        try (var merged = new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(
                Files.newOutputStream(dir.resolve("merged.htp.tsv.gz"),StandardOpenOption.CREATE_NEW)),
                StandardCharsets.UTF_8))) {
            merged.write(HEADER + "\n");
            job.process(pins,merged,table);
        }
        definition.check();
        for (var pin : pins) pin.check();
        if (job.omnibus == 0) throw new IOException("No GENE_P groups. Check the HTP model names, masks and groups");
        manifest.put("definition_sha256",definition.sha256());
        manifest.put("htp_sha256",pins.stream().map(Impute5Original.Pin::sha256).toList());
        manifest.put("input_rows",job.inputRows);
        manifest.put("retained_rows",job.retained);
        manifest.put("prior_gene_tests_removed",job.skipped);
        manifest.put("unmatched_masks",job.unused);
        manifest.put("family_combinations",job.familyTests);
        manifest.put("omnibus_results",job.omnibus);
        if (job.unused > 0) warnings.add(job.unused + " test rows have masks outside --genep-def. "
                + "They remain in the merged file. Review the mask definitions before interpreting GENE_P.");
        if (job.tail > 0) warnings.add(job.tail + " tail probabilities need scientific notation or LOG10P. "
                + "Use log10p in results.tsv to avoid rounding to zero.");
    }

    private void process(List<Impute5Original.Pin> pins, BufferedWriter merged, TableWriter table) throws IOException {
        var queue = new PriorityQueue<>(Comparator.comparing((Input input) -> input.pos).thenComparingInt(i -> i.order));
        var readers = new ArrayList<BufferedReader>();
        try {
            for (var pin : pins) {
                var reader = FollowupSupport.textReader(pin.path());
                readers.add(reader);
                var input = new Input(pin.path(),reader,readers.size());
                if (input.advance()) queue.add(input);
            }
            while (!queue.isEmpty()) {
                Position pos = queue.element().pos;
                chromosome = queue.element().fields[1];
                do {
                    Input input = queue.remove();
                    try {
                        if (!chromosome.equals(input.fields[1]))
                            throw new IOException("Inconsistent chromosome labels at this position");
                        if (consume(input.fields,pos)) {
                            merged.write(input.raw);
                            merged.write('\n');
                            retained++;
                        }
                    } catch (IOException e) {
                        throw new IOException(input.file + " line " + input.line + ". " + e.getMessage(),e);
                    }
                    if (input.advance()) queue.add(input);
                } while (!queue.isEmpty() && queue.element().pos.equals(pos));
                emit(pos,merged,table);
                active.clear();
                origins.clear();
            }
        } finally {
            for (var reader : readers) reader.close();
        }
    }

    private boolean consume(String[] r, Position pos) throws IOException {
        inputRows++;
        String name = r[0], alt = r[4], model = r[7];
        if (name.endsWith(".GENE") && !model.contains("SBAT")) { skipped++; return false; }
        Family family = null;
        List<String> labels;
        if (alt.equals("set")) {
            if (!sbat.containsKey(model)) return true;
            family = Family.SBAT;
            labels = List.of(sbat.get(model));
        } else {
            for (Family f : List.of(Family.ACATV,Family.BURDEN,Family.SKATO))
                if (models.get(f).equals(model)) family = f;
            if (family == null || !r[3].equals("ref")) return true;
            int split = name.indexOf("." + alt);
            if (split <= 0) throw new IOException("Model " + model + " needs Name containing .Alt for " + name);
            int end = name.indexOf('.',split+1);
            String mask = name.substring(split+1,end < 0 ? name.length() : end);
            name = name.substring(0,split);
            labels = masks.get(mask);
            if (labels == null) { unused++; return true; }
        }
        var gene = new Gene(name,r[5],r[6]);
        if (!positions.computeIfAbsent(gene,k -> pos).equals(pos))
            throw new IOException("Conflicting positions for " + gene);
        double log = RemetaAcat.read(r[11],r[21]);
        if (log > 307) tail++;
        String source = "";
        for (String s : r[21].split(";")) if (s.startsWith("SOURCE=")) source = s.substring(7);
        origins.computeIfAbsent(gene,k -> new EnumMap<>(Family.class))
                .merge(family,source,(a,b) -> a.isEmpty() ? b : a.equals(b) ? a : "MULTI");
        var buckets = active.computeIfAbsent(gene,k -> new LinkedHashMap<>());
        for (String group : labels) buckets.computeIfAbsent(group,k -> new Bucket()).add(family,log);
        return true;
    }

    private void emit(Position pos, BufferedWriter merged, TableWriter table) throws IOException {
        for (var entry : active.entrySet()) {
            var gene = entry.getKey();
            for (String group : groups) {
                Bucket b = entry.getValue().get(group);
                if (b == null) continue;
                var scores = new ArrayList<Double>();
                var sources = new LinkedHashSet<String>();
                for (var test : b.tests.entrySet()) {
                    Family family = test.getKey();
                    double log = RemetaAcat.combine(test.getValue());
                    scores.add(log);
                    String source = origins.get(gene).get(family);
                    if (!source.isEmpty()) sources.add(source);
                    result(merged,table,pos,gene,group,family.name(),models.get(family),test.getValue().size(),log,source);
                    familyTests++;
                }
                result(merged,table,pos,gene,group,"GENE_P","GENE_P",scores.size(),RemetaAcat.combine(scores),
                        sources.size() > 1 ? "MULTI" : sources.stream().findFirst().orElse(""));
                omnibus++;
            }
        }
    }

    private void result(BufferedWriter merged, TableWriter table, Position pos, Gene gene, String group,
                        String family, String model, int count, double log, String source) throws IOException {
        String p = RemetaAcat.probability(log);
        table.printRecord(gene.name,gene.trait,gene.cohort,group,family,count,p,log,"NA","NA",chromosome,pos.base);
        String[] row = new String[22];
        Arrays.fill(row,"NA");
        row[0] = gene.name;
        row[1] = chromosome;
        row[2] = Integer.toString(pos.base);
        row[3] = "ref";
        row[4] = "set";
        row[5] = gene.trait;
        row[6] = gene.cohort;
        row[7] = model+"_"+group;
        row[11] = p;
        row[21] = "LOG10P=" + log + (source.isEmpty() ? "" : ";SOURCE=" + source);
        merged.write(String.join("\t",row));
        merged.write('\n');
    }
}
