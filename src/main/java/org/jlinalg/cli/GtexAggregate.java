/* SPDX-License-Identifier: GPL-3.0-or-later
 * Broad aggregate_rsem_results.py behavior. License in META-INF/licenses/gtex-pipeline.txt. */
package org.jlinalg.cli;

import java.io.*;
import java.math.*;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import org.apache.commons.csv.CSVFormat;

/** Outer-align RSEM feature indices while retaining input sample order and the first sample's annotation. */
final class GtexAggregate {
    private GtexAggregate() {}
    private static final Set<String> METRICS = Set.of("expected_count","TPM","FPKM","IsoPct");
    private static final Set<String> NA = Set.of("","NA","N/A","n/a","NaN","nan","-NaN","-nan","NULL","null","None",
            "#N/A","#N/A N/A","#NA","<NA>","-1.#IND","1.#IND","-1.#QNAN","1.#QNAN");
    private static final CSVFormat TSV = CSVFormat.DEFAULT.builder().setDelimiter('\t').setRecordSeparator('\n').get();
    private static final CSVFormat INPUT = TSV.builder().setHeader().setSkipHeaderRecord(true).get();
    private static final MathContext FIVE = new MathContext(5,RoundingMode.HALF_EVEN);

    record Plan(List<Path> files, List<String> samples, List<String> metrics, String index, String annotation,
                String prefix, int chunkSize, boolean parquet) {
        String basename(String metric) {
            return prefix + (index.equals("gene_id") ? ".rsem_genes_" : ".rsem_transcripts_")
                    + metric.toLowerCase(Locale.ROOT) + (parquet ? ".parquet" : ".txt.gz");
        }
    }

    static Plan plan(Map<String,String> opts) throws IOException {
        Path list = Path.of(FollowupSupport.required(opts,"rsem-list"));
        String body = Files.readString(list,StandardCharsets.UTF_8).replace("\r\n","\n").replace('\r','\n').strip();
        if (body.isEmpty()) throw new IOException("Empty RSEM file list");
        List<String> lines = List.of(body.split("\n",-1));
        var paths = new ArrayList<Path>();
        var samples = new ArrayList<String>();
        boolean genes = true, transcripts = true;
        for (String line : lines) {
            if (line.isEmpty()) throw new IOException("Empty row in RSEM file list");
            // The original resolves relative paths from the invocation directory, independent of the list file.
            Path path = Path.of(line).toAbsolutePath().normalize();
            String name = path.getFileName().toString();
            paths.add(path);
            int dot = name.indexOf('.');
            samples.add(dot < 0 ? name : name.substring(0,dot));
            genes &= name.contains("gene");
            transcripts &= name.contains("isoform");
        }
        if (!genes && !transcripts) throw new IOException("Use exclusively gene or isoform files, identified by the original filename convention");
        var metrics = List.of(FollowupSupport.required(opts,"columns").split(",",-1));
        if (!METRICS.containsAll(metrics) || new HashSet<>(metrics).size() != metrics.size())
            throw new IOException("Choose distinct metrics from expected_count,TPM,FPKM,IsoPct");
        int chunk = FollowupSupport.integer(opts,"chunk-size",500,1,Integer.MAX_VALUE);
        boolean parquet = FollowupSupport.bool(opts,"parquet",false);
        return new Plan(paths,samples,metrics,transcripts ? "transcript_id" : "gene_id",transcripts ? "gene_id" : "transcript_id(s)",
                GtexPipelineCli.prefix(opts),chunk,parquet);
    }

    static String format(float value) {
        if (Float.isNaN(value)) return "";
        if (!Float.isFinite(value)) return value < 0 ? "-inf" : "inf";
        if (value == 0) return Float.floatToRawIntBits(value) < 0 ? "-0" : "0";
        if (value == (int)value && Math.abs(value) < 100000) return Integer.toString((int)value);
        // Python's %.5g rounds the exact promoted float32 to five significant digits with ties to even.
        BigDecimal rounded = new BigDecimal((double)value).round(FIVE).stripTrailingZeros();
        int exponent = rounded.precision() - rounded.scale() - 1;
        if (exponent >= -4 && exponent < 5) return rounded.toPlainString();
        int magnitude = Math.abs(exponent);
        return rounded.movePointLeft(exponent).stripTrailingZeros().toPlainString() + "e" + (exponent < 0 ? "-" : "+")
                + (magnitude < 10 ? "0" : "") + magnitude;
    }

    private static float number(String field) {
        if (NA.contains(field)) return Float.NaN;
        return switch (field.trim().toLowerCase(Locale.ROOT)) {
            case "+inf","inf","infinity","+infinity" -> Float.POSITIVE_INFINITY;
            case "-inf","-infinity" -> Float.NEGATIVE_INFINITY;
            default -> Float.parseFloat(field);
        };
    }

    private static int column(List<String> names, String key) throws IOException {
        int i = names.indexOf(key);
        if (i < 0) throw new IOException("Missing RSEM column " + key);
        return i;
    }

    private static final class Features {
        final List<String> ids = new ArrayList<>(), annotations = new ArrayList<>();
        final Map<String,Integer> position = new HashMap<>();
        int firstRows;
        boolean repeats;
        int add(String id, String annotation) {
            int row = ids.size();
            ids.add(id); annotations.add(annotation);
            if (position.putIfAbsent(id,row) != null) repeats = true;
            return row;
        }
    }

    /** Float buffers for one sample are spooled in union-index order. Later union rows remain implicitly missing. */
    private static void spool(Plan plan, int sample, Features index, Path path) throws IOException {
        int width = plan.metrics.size();
        float[] values = new float[Math.multiplyExact(Math.max(64,index.ids.size()),width)];
        Arrays.fill(values,Float.NaN);
        BitSet seen = new BitSet();
        int records = 0;
        try (var in = FollowupSupport.textReader(plan.files.get(sample)); var csv = INPUT.parse(in)) {
            List<String> header = csv.getHeaderNames();
            int idColumn = column(header,plan.index);
            int annotColumn = sample == 0 ? column(header,plan.annotation) : -1;
            int[] numeric = new int[width];
            for (int m=0;m<width;m++) numeric[m] = column(header,plan.metrics.get(m));
            for (var r : csv) {
                String rawId = r.get(idColumn);
                String id = NA.contains(rawId) ? "" : rawId;
                int row;
                if (sample == 0) {
                    String annotation = r.get(annotColumn);
                    row = index.add(id,NA.contains(annotation) ? "" : annotation);
                } else if (index.repeats) {
                    if (records >= index.firstRows || !index.ids.get(records).equals(id))
                        throw new IOException("Cannot reindex an RSEM table with duplicate feature IDs");
                    row = records;
                } else {
                    Integer known = index.position.get(id);
                    row = known == null ? index.add(id,"") : known;
                    if (seen.get(row)) throw new IOException("Cannot align a duplicate RSEM feature ID: " + id);
                }
                seen.set(row);
                int offset = Math.multiplyExact(row,width);
                if (offset >= values.length) {
                    int old = values.length;
                    values = Arrays.copyOf(values,Math.max(Math.addExact(offset,width),Math.multiplyExact(old,2)));
                    Arrays.fill(values,old,values.length,Float.NaN);
                }
                for (int m=0;m<width;m++) {
                    String field = numeric[m] < r.size() ? r.get(numeric[m]) : "";
                    values[offset+m] = number(field);
                }
                records++;
            }
        }
        if (sample == 0) index.firstRows = records;
        if (index.repeats && records != index.firstRows) throw new IOException("Duplicate RSEM feature indices have different lengths");
        int used = Math.multiplyExact(index.ids.size(),width);
        try (var out = new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(path,StandardOpenOption.CREATE_NEW)))) {
            for (int i=0;i<used;i++) out.writeFloat(values[i]);
        }
    }

    /** pandas to_csv uses minimal quoting, doubled double quotes and LF record boundaries. */
    private static final class Fields implements AutoCloseable {
        private final BufferedWriter out;
        private boolean first = true;
        Fields(OutputStream stream) {
            out = new BufferedWriter(new OutputStreamWriter(stream, StandardCharsets.UTF_8),65536);
        }
        void print(String text) throws IOException {
            if (!first) out.write('\t');
            first = false;
            if (text.indexOf('"') >= 0 || text.indexOf('\t') >= 0 || text.indexOf('\n') >= 0) {
                out.write('"'); out.write(text.replace("\"","\"\"")); out.write('"');
            } else out.write(text);
        }
        void println() throws IOException { out.write('\n'); first = true; }
        @Override public void close() throws IOException { out.close(); }
    }

    private static final class Output implements AutoCloseable {
        final Plan plan;
        final Fields printer;
        final Path product, raw;
        final Map<Integer,String> formatted = new HashMap<>();
        Output(Plan plan,String metric,Path out,Path scratch) throws IOException {
            this.plan = plan;
            product = out.resolve(plan.basename(metric));
            raw = scratch.resolve(metric+".tsv");
            OutputStream stream = plan.parquet ? Files.newOutputStream(raw) : new GZIPOutputStream(Files.newOutputStream(product),65536);
            printer = new Fields(stream);
            if (!plan.parquet) {
                printer.print(plan.index); printer.print(plan.annotation);
                for (String sample : plan.samples) printer.print(sample);
                printer.println();
            }
        }
        void value(float number) throws IOException {
            if (plan.parquet) { printer.print(Float.isNaN(number) ? "" : Float.toString(number)); return; }
            if (formatted.size() >= 65536) formatted.clear();
            int key = Float.floatToRawIntBits(number);
            String text = formatted.get(key);
            if (text == null) { text = format(number); formatted.put(key,text); }
            printer.print(text);
        }
        @Override public void close() throws IOException { printer.close(); }
    }

    private static void writeTile(List<Output> outputs, Plan plan, Features features, Path scratch, int from, int rows) throws IOException {
        int width = outputs.size(), cells = Math.multiplyExact(width,rows);
        float[][] values = new float[plan.files.size()][cells];
        ByteBuffer bytes = ByteBuffer.allocate(Math.multiplyExact(4,cells));
        for (int s=0;s<values.length;s++) {
            Arrays.fill(values[s],Float.NaN);
            try (FileChannel file = FileChannel.open(scratch.resolve("sample-"+s))) {
                file.position((long)from * width * 4);
                bytes.clear();
                while (bytes.hasRemaining() && file.read(bytes) >= 0) { /* contiguous tile */ }
                bytes.flip();
                bytes.asFloatBuffer().get(values[s],0,bytes.remaining()/4);
            }
        }
        for (int i=0;i<rows;i++) {
            for (int m=0;m<width;m++) {
                Output writer = outputs.get(m);
                String id = features.ids.get(from+i);
                if (!plan.parquet) writer.printer.print(id);
                writer.printer.print(features.annotations.get(from+i));
                for (float[] sample : values) writer.value(sample[i*width+m]);
                if (plan.parquet) writer.printer.print(id);
                writer.printer.println();
            }
        }
    }

    static Map<String,Object> write(Plan plan, Path out, Path scratch) throws Exception {
        Features features = new Features();
        var chunkNames = new HashSet<String>();
        for (int s=0;s<plan.files.size();s++) {
            if (s % plan.chunkSize == 0) chunkNames.clear();
            if (!chunkNames.add(plan.samples.get(s))) throw new IOException("The upstream HDF chunk requires unique sample labels: " + plan.samples.get(s));
            spool(plan,s,features,scratch.resolve("sample-"+s));
        }
        List<Output> writers = new ArrayList<>();
        try {
            for (String metric : plan.metrics) writers.add(new Output(plan,metric,out,scratch));
            int tile = (int)Math.max(1,Math.min(8192,4_000_000L/plan.files.size()/plan.metrics.size()));
            for (int i=0;i<features.ids.size();i+=tile)
                writeTile(writers,plan,features,scratch,i,Math.min(tile,features.ids.size()-i));
        } finally {
            IOException failure = null;
            for (Output writer : writers) try { writer.close(); } catch (IOException ex) { failure = ex; }
            if (failure != null) throw failure;
        }
        if (plan.parquet) for (Output writer : writers)
            GtexParquet.writeAggregation(writer.raw,writer.product,plan.annotation,plan.samples,plan.index);
        var warnings = new ArrayList<String>();
        int newRows = features.ids.size()-features.firstRows;
        if (newRows != 0) warnings.add(newRows+" features were absent from the first sample. Their annotations are empty in the original outer join.");
        if (new HashSet<>(plan.samples).size() != plan.samples.size()) warnings.add("Repeated filename-derived sample IDs appear in separate input chunks.");
        return Map.of("samples",plan.files.size(),"features",features.ids.size(),"first_sample_features",features.firstRows,"warnings",warnings);
    }
}
