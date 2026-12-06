/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import com.google.gson.GsonBuilder;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.tribble.Feature;
import htsjdk.tribble.index.tabix.TabixFormat;
import htsjdk.tribble.index.tabix.TabixIndexCreator;

/** Broad eqtl_prepare_expression.py with the normalization and I/O behavior of pyQTL 0.1.10. */
final class GtexPrepareExpression {
    private GtexPrepareExpression() {}

    private record Tss(String getContig, int getStart, String gene, int chromosomeOrder) implements Feature {
        public int getEnd() { return getStart; }
    }

    static Map<String,Object> write(Map<String,String> options, Path out) throws Exception {
        List<String> selected = options.containsKey("sample-ids") ? lines(Path.of(options.get("sample-ids"))) : null;
        var counts = GtexPrepMatrix.read(Path.of(options.get("counts")), selected);
        var tpm = GtexPrepMatrix.read(Path.of(options.get("tpm")), selected);
        if (!counts.samples().equals(tpm.samples())) throw new IOException("Sample IDs and their order in the selected TPM and read counts must match.");
        List<String> participants = participants(Path.of(options.get("sample-to-participant")), counts.samples());
        int samples = participants.size();
        String mode = options.getOrDefault("normalization-method", "tmm").toLowerCase(Locale.ROOT);
        if (!mode.equals("tmm") && !mode.equals("qn")) throw new IOException("Select tmm or qn as the normalization method.");
        boolean convert = flag(options, "convert-tpm");
        if (convert) {
            double[] sum = new double[samples];
            for (double[] row : tpm.values()) {
                for (int j = 0; j < samples; j++) if (!Double.isNaN(row[j])) sum[j] += row[j];
            }
            if (tpm.storage() == GtexPrepNormalization.Storage.FLOAT) {
                for (int j = 0; j < samples; j++) sum[j] = GtexPrepNormalization.pairwiseFloatSum(tpm.values(),j,0,tpm.values().length);
            }
            for (double[] row : tpm.values()) {
                for (int j = 0; j < samples; j++) {
                    double relative = row[j] / sum[j];
                    row[j] = tpm.storage() == GtexPrepNormalization.Storage.FLOAT ? (float) relative * 1e6f : relative * 1e6;
                }
            }
        }
        double fraction = finite(options.getOrDefault("sample-frac-threshold","0.2"), "sample-frac-threshold");
        double minTpm = finite(options.getOrDefault("tpm-threshold","0.1"), "tpm-threshold");
        int minCount = Integer.parseInt(options.getOrDefault("count-threshold","6"));
        double minSamples = fraction * samples;
        boolean tmm = mode.equals("tmm");
        boolean[] mask = filter(tpm, counts, minTpm, minCount, minSamples, tmm);
        var source = tmm ? counts : tpm;
        double[] effective = tmm ? GtexPrepNormalization.effectiveLibraries(counts.values(),samples,counts.storage()) : null;
        List<String> retained = new ArrayList<>();
        List<double[]> kept = new ArrayList<>();
        for (int i = 0; i < mask.length; i++) {
            if (!mask[i]) continue;
            double[] row = source.values()[i];
            if (tmm) {
                for (int j = 0; j < samples; j++) row[j] = row[j] / effective[j] * 1e6;
            }
            kept.add(row);
            retained.add(source.genes().get(i));
        }
        double[][] rows = kept.toArray(double[][]::new);
        if (!tmm) GtexPrepNormalization.quantiles(rows, samples, convert && tpm.storage() == GtexPrepNormalization.Storage.INTEGER ? GtexPrepNormalization.Storage.DOUBLE : tpm.storage());
        GtexPrepNormalization.inverseNormal(rows,samples);

        Map<String,List<double[]>> byGene = new HashMap<>();
        for (int i = 0; i < rows.length; i++) byGene.computeIfAbsent(retained.get(i), key -> new ArrayList<>()).add(rows[i]);
        Set<String> chromosomes = new HashSet<>();
        if (options.containsKey("chrs")) chromosomes.addAll(lines(Path.of(options.get("chrs"))));
        else {
            for (int i = 1; i <= 22; i++) chromosomes.add("chr" + i);
            chromosomes.add("chrX");
        }
        List<Tss> tss = tss(Path.of(options.get("gtf")), chromosomes, byGene.keySet());
        String prefix = GtexPipelineCli.prefix(options);
        boolean parquet = flag(options,"parquet");
        int written = parquet ? writeParquet(out.resolve(prefix + ".expression.bed.parquet"), tss, byGene, participants)
                : writeBed(out.resolve(prefix + ".expression.bed.gz"), tss, byGene, participants);
        Map<String,Object> audit = new LinkedHashMap<>();
        audit.put("normalization_method",mode);
        audit.put("input_genes",counts.values().length);
        audit.put("samples",samples);
        audit.put("filtered_genes",rows.length);
        audit.put("output_rows",written);
        long undefined = Arrays.stream(rows).filter(r -> Double.isNaN(r[0])).count();
        List<String> warnings = new ArrayList<>();
        if (undefined != 0) warnings.add(undefined + " normalized genes have undefined values. Inspect the count libraries, shared expressed genes and TPM conversion denominators. The output retains missing phenotypes.");
        if (written == 0) warnings.add("No expression rows matched the filter, chromosome set and transcript gene IDs. Check the sample selection, expression thresholds, GTF feature type and gene-ID versions.");
        audit.put("warnings",warnings);
        return audit;
    }

    private static boolean flag(Map<String,String> options, String key) throws IOException {
        String v = options.getOrDefault(key,"false");
        if (v.equals("true")) return true;
        if (v.equals("false")) return false;
        throw new IOException("--" + key + " takes true or false.");
    }

    private static double finite(String s, String name) throws IOException {
        double d = Double.parseDouble(s);
        if (!Double.isFinite(d)) throw new IOException("--" + name + " must be finite.");
        return d;
    }

    private static boolean[] sufficient(double[][] matrix, double minValue, double minSamples) {
        boolean[] result = new boolean[matrix.length];
        for (int i = 0; i < result.length; i++) {
            int n = 0;
            for (double v : matrix[i]) if (v >= minValue) n++;
            result[i] = n >= minSamples;
        }
        return result;
    }

    static boolean[] filter(GtexPrepMatrix tpm, GtexPrepMatrix counts, double minTpm, int minCount, double minSamples, boolean tmm) throws IOException {
        boolean[] t = sufficient(tpm.values(),minTpm,minSamples), c = sufficient(counts.values(),minCount,minSamples);
        if (tpm.genes().equals(counts.genes())) {
            for (int i = 0; i < t.length; i++) t[i] &= c[i];
            return t;
        }
        // Pandas aligns unlike Series labels before '&', then Broad applies the resulting .values by position.
        var left = flagsByGene(tpm.genes(),t);
        var right = flagsByGene(counts.genes(),c);
        Set<String> keys = new TreeSet<>(left.keySet());
        keys.addAll(right.keySet());
        boolean[] aligned = new boolean[tmm ? c.length : t.length];
        int index = 0;
        for (String gene : keys) {
            List<Boolean> a = left.getOrDefault(gene,List.of(false));
            List<Boolean> b = right.getOrDefault(gene,List.of(false));
            if ((long) a.size() * b.size() > aligned.length - index) throw maskLength(tmm);
            for (boolean x : a) for (boolean y : b) aligned[index++] = x && y;
        }
        if (index != aligned.length) throw maskLength(tmm);
        return aligned;
    }

    private static Map<String,List<Boolean>> flagsByGene(List<String> genes, boolean[] flags) {
        Map<String,List<Boolean>> result = new HashMap<>();
        for (int i = 0; i < flags.length; i++) result.computeIfAbsent(genes.get(i), k -> new ArrayList<>()).add(flags[i]);
        return result;
    }

    private static IOException maskLength(boolean tmm) {
        return new IOException("The aligned expression filter length differs from the "
                + (tmm ? "count" : "TPM") + " matrix. Supply compatible gene axes and ordering for this normalization.");
    }

    private static List<String> lines(Path path) throws IOException {
        return Files.readAllLines(path, StandardCharsets.UTF_8);
    }

    private static List<String> participants(Path path,List<String> samples) throws IOException {
        Map<String,String> lookup = new HashMap<>();
        for (String line : lines(path)) {
            if (line.isBlank()) continue;
            String[] fields = line.split("\t",-1);
            if (fields.length != 2 || fields[0].isEmpty() || fields[1].isEmpty() || lookup.put(fields[0],fields[1]) != null)
                throw new IOException("The sample-to-participant table requires two headerless columns and unique sample IDs.");
        }
        List<String> result = new ArrayList<>();
        for (String sample : samples) {
            String donor = lookup.get(sample);
            if (donor == null) throw new IOException("Missing participant mapping for sample " + sample);
            result.add(donor);
        }
        return result;
    }

    static final Pattern GENE_ID = Pattern.compile("(?:^|;)\\s*gene_id\\s+\"?([^\";\\s]+)\"?\\s*;");
    static final Pattern GENE_NAME = Pattern.compile("(?:^|;)\\s*gene_name\\s+\"?([^\";\\s]+)");
    private static List<Tss> tss(Path gtf,Set<String> chrs,Set<String> genes) throws IOException {
        List<Tss> tss = new ArrayList<>();
        try (var input = GtexPrepMatrix.reader(gtf)) {
            for (String line; (line = input.readLine()) != null;) {
                if (line.startsWith("#") || line.isEmpty()) continue;
                String[] row = line.split("\t",-1);
                if (row.length < 3 || !row[2].equals("transcript")) continue;
                if (row.length != 9) throw new IOException("Incomplete transcript row in " + gtf);
                var id = GENE_ID.matcher(row[8]);
                if (!id.find() || !GENE_NAME.matcher(row[8]).find()) throw new IOException("Transcript requires gene_id and gene_name attributes: " + row[8]);
                int pos = switch (row[6]) {
                    case "+" -> Integer.parseInt(row[3]);
                    case "-" -> Integer.parseInt(row[4]);
                    default -> throw new IOException("Transcript strand must be + or - for " + id.group(1));
                };
                if (!chrs.contains(row[0]) || !genes.contains(id.group(1))) continue;
                if (pos <= 0) throw new IOException("Transcript TSS must be positive for " + id.group(1));
                int chr;
                try { chr = Integer.parseInt(row[0].replace("chr","").replace("X","23")); }
                catch (NumberFormatException e) { throw new IOException("The original pyQTL BED sorter requires numeric chromosomes or X; check selected chromosomes: " + row[0],e); }
                tss.add(new Tss(row[0],pos,id.group(1),chr));
            }
        }
        tss.sort(Comparator.comparingInt(Tss::chromosomeOrder).thenComparingInt(Tss::getStart));
        return tss;
    }

    private static String row(Tss tss,double[] values) {
        StringBuilder line = new StringBuilder(tss.getContig).append('\t').append(tss.getStart - 1).append('\t')
                .append(tss.getStart).append('\t').append(tss.gene);
        for (double x : values) {
            line.append('\t');
            if (!Double.isNaN(x)) line.append(x);
        }
        return line.append('\n').toString();
    }

    private static int writeBed(Path path,List<Tss> peaks,Map<String,List<double[]>> values,List<String> columns) throws IOException {
        int count = 0;
        var creator = new TabixIndexCreator(TabixFormat.BED);
        try (var bg = new BlockCompressedOutputStream(path.toFile())) {
            bg.write(("#chr\tstart\tend\tgene_id\t"+String.join("\t",columns)+"\n").getBytes(StandardCharsets.UTF_8));
            for (var tss : peaks) {
                if (tss.getStart > 1 << 29) throw new IOException("TSS exceeds tabix TBI range. Use --parquet true for long chromosomes.");
                for (double[] expression : values.get(tss.gene)) {
                    creator.addFeature(tss,bg.getFilePointer());
                    bg.write(row(tss,expression).getBytes(StandardCharsets.UTF_8));
                    count++;
                }
            }
            creator.finalizeIndex(bg.getFilePointer()).write(Path.of(path + ".tbi"));
        }
        return count;
    }

    private static int writeParquet(Path path,List<Tss> peaks,Map<String,List<double[]>> values,List<String> samples) throws Exception {
        List<String> columns = new ArrayList<>(List.of("chr","start","end","gene_id"));
        columns.addAll(samples);
        if (columns.stream().map(s -> s.toLowerCase(Locale.ROOT)).distinct().count() != columns.size())
            throw new IOException("Participant IDs must give unique Parquet columns; use BED for an explicitly duplicated participant.");
        Path temp = Files.createTempFile(path.getParent(),"gtex-expression-",".tsv");
        int n = 0;
        try {
            try (var writer = Files.newBufferedWriter(temp)) {
                writer.write(String.join("\t", columns) + "\n");
                for (var tss : peaks) for (double[] expression : values.get(tss.gene)) {
                    writer.write(row(tss,expression));
                    n++;
                }
            }
            var pandasCols = new ArrayList<Map<String,String>>();
            StringJoiner sqlSchema = new StringJoiner(",","{","}");
            for (int i = 0; i < columns.size(); i++) {
                String name = columns.get(i);
                String type = i == 0 || i == 3 ? "VARCHAR" : i < 3 ? "BIGINT" : "DOUBLE";
                String dtype = type.equals("VARCHAR") ? "unicode" : type.equals("BIGINT") ? "int64" : "float64";
                sqlSchema.add(GtexParquet.literal(name)+":"+GtexParquet.literal(type));
                var field = new LinkedHashMap<>(Map.of("name",name,"field_name",name,"pandas_type",dtype,
                        "numpy_type",dtype.equals("unicode") ? "object" : dtype));
                field.put("metadata",null);
                pandasCols.add(field);
            }
            Map<String,Object> range = new LinkedHashMap<>();
            range.put("kind","range");
            range.put("name",null);
            range.put("start",0);
            range.put("stop",n);
            range.put("step",1);
            var metadata = Map.of("columns",pandasCols,"column_indexes",List.of(),"index_columns",List.of(range),
                    "creator",Map.of("library","OmicsMatic"),"pandas_version","2.2.3");
            String query = "SELECT * FROM read_csv(" + GtexParquet.literal(temp.toString()) +
                    ",header=true,delim='\\t',quote='',escape='',columns=" + sqlSchema + ")";
            try (var db = GtexParquet.open()) { GtexParquet.write(db,query,path,new GsonBuilder().serializeNulls().create().toJson(metadata)); }
        } finally { Files.deleteIfExists(temp); }
        return n;
    }
}
