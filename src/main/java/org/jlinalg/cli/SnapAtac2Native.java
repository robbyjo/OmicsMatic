/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.SortingCollection;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;

/** SnapATAC2 fragment-import QC and per-end tile counts for the two study editions. */
final class SnapAtac2Native {
    private SnapAtac2Native() {}

    record Fragment(int barcode, int chrom, long start, long end, long count, int strand) {}

    private static final class Codec implements SortingCollection.Codec<Fragment> {
        private DataInputStream input;
        private DataOutputStream output;
        @Override public void setInputStream(InputStream stream) { input = new DataInputStream(stream); }
        @Override public void setOutputStream(OutputStream stream) { output = new DataOutputStream(stream); }
        @Override public Codec clone() { return new Codec(); }
        @Override public void encode(Fragment f) {
            try {
                output.writeInt(f.barcode); output.writeInt(f.chrom);
                output.writeLong(f.start); output.writeLong(f.end); output.writeLong(f.count); output.writeByte(f.strand);
            } catch (IOException e) { throw new UncheckedIOException(e); }
        }
        @Override public Fragment decode() {
            try {
                int high = input.read();
                if (high < 0) return null;
                int barcode = high << 24 | input.readUnsignedByte() << 16 | input.readUnsignedByte() << 8 | input.readUnsignedByte();
                return new Fragment(barcode, input.readInt(), input.readLong(), input.readLong(), input.readLong(), input.readByte());
            } catch (IOException e) { throw new UncheckedIOException(e); }
        }
    }

    static int compareLabels(String a, String b) {
        for (int i = 0, j = 0; i < a.length() && j < b.length();) {
            int ac = a.codePointAt(i), bc = b.codePointAt(j);
            if (ac != bc) return Integer.compare(ac, bc);
            i += Character.charCount(ac); j += Character.charCount(bc);
        }
        return Integer.compare(a.length(), b.length());
    }

    static BufferedWriter gzipWriter(Path path) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(path), 65536), StandardCharsets.UTF_8));
    }

    static void run(Map<String,String> options, Map<String,Path> inputs, Path results) throws IOException {
        String version = options.getOrDefault("version", "2.4.0");
        boolean legacy = version.equals("1.99.99.3");
        if (!legacy && !version.equals("2.4.0")) throw new IOException("Unsupported SnapATAC2 edition " + version);
        int minFragments = FollowupSupport.integer(options, "min-fragments", legacy ? 1500 : 1000, 0, Integer.MAX_VALUE);
        double minTsse = FollowupSupport.number(options, "min-tsse", legacy ? 2 : 10);
        String rule = options.getOrDefault("qc-rule", "both-pass");
        int bin = options.containsKey("bin-size") ? FollowupSupport.integer(options, "bin-size", 500, 1, Integer.MAX_VALUE) : 0;
        var excluded = new LinkedHashSet<String>();
        if (options.containsKey("exclude-chroms")) {
            String labels = options.get("exclude-chroms");
            if (!labels.isEmpty()) for (String s : labels.split(",", -1)) {
                if (s.isBlank()) throw new IOException("Supply comma-separated chromosome names for --exclude-chroms.");
                excluded.add(s);
            }
        } else if (!legacy) excluded.addAll(List.of("chrM", "M", "chrY", "Y"));
        var genome = SnapAtac2NativeGenome.read(inputs.get("chrom-sizes"), inputs.get("annotation"), bin, excluded);
        Files.createDirectory(results);
        Path scratch = Files.createTempDirectory(results.getParent(), ".native-fragment-sort-");
        var barcodeNames = new ArrayList<String>();
        var barcodeIds = new HashMap<String,Integer>();
        var sort = SortingCollection.newInstance(Fragment.class, new Codec(),
                (a,b) -> compareLabels(barcodeNames.get(a.barcode), barcodeNames.get(b.barcode)), 150_000, scratch);
        try {
            long rows = readFragments(inputs.get("fragments"), legacy, genome, barcodeIds, barcodeNames, sort);
            sort.doneAdding();
            sort.setDestructiveIteration(true);
            var warnings = new ArrayList<String>();
            if (rule.equals("either-pass")) warnings.add("The selected either-pass rule retains cells meeting either threshold. Original filter_cells applies both minima.");
            long passed;
            try (var reader = sort.iterator();
                 var qc = Files.newBufferedWriter(results.resolve("qc.tsv"));
                 var sizes = gzipWriter(results.resolve("fragment-sizes.tsv.gz"));
                 var tiles = new SnapAtac2NativeTiles(genome, bin, results, scratch)) {
                qc.write("barcode\tn_fragment\ttsse\tfrac_dup\tfrac_mito\tkeep\n");
                sizes.write("barcode\tlength_bp\tfragment_rows\n");
                var cell = new SnapAtac2NativeCell(genome, bin);
                int previous = -1;
                while (reader.hasNext()) {
                    Fragment f = reader.next();
                    if (previous != f.barcode && previous >= 0) {
                        cell.emit(barcodeNames.get(previous), minFragments, minTsse, rule, qc, sizes, tiles);
                        cell.clear();
                    }
                    cell.add(f);
                    previous = f.barcode;
                }
                if (previous >= 0) cell.emit(barcodeNames.get(previous), minFragments, minTsse, rule, qc, sizes, tiles);
                passed = tiles.kept;
                if (cell.zeroTotal) warnings.add("Zero total multiplicity occurred for a barcode. Its duplicate fraction is nonfinite. Check input multiplicities.");
                if (cell.wrapped) warnings.add("At least one insertion position reached 256 calls in a cell. Tile counts retain the original unsigned-byte site count behavior. Review high-coverage positions.");
            }
            if (passed == 0) warnings.add("No barcode passed the selected QC rule. Check annotation transcript features, chromosome names and the two thresholds before downstream analysis.");
            if (genome.transcripts == 0) warnings.add("No transcript features were found. TSS enrichment is zero. Supply the matching genome annotation with transcript records.");
            var hashes = new TreeMap<String,String>();
            try (var files = Files.list(results)) {
                for (Path file : files.toList()) hashes.put(file.getFileName().toString(), FollowupSupport.hash(file));
            }
            var report = new LinkedHashMap<String,Object>();
            report.put("operation", "qc-native"); report.put("version", version);
            report.put("status", passed == 0 ? "unreportable" : warnings.isEmpty() ? "completed" : "completed-with-warnings");
            report.put("warnings", warnings); report.put("fragment_rows", rows);
            report.put("input_barcodes", barcodeNames.size()); report.put("retained_barcodes", passed);
            report.put("min_fragments", minFragments); report.put("min_tsse", minTsse); report.put("qc_rule", rule);
            if (bin > 0) { report.put("bin_size", bin); report.put("excluded_chromosomes", excluded); report.put("tile_columns", genome.tileCount); }
            report.put("outputs_sha256", hashes);
            Files.writeString(results.resolve("run.json"), RegenieRuntime.json(report) + "\n");
        } catch (UncheckedIOException e) { throw e.getCause(); }
        finally { sort.cleanup(); PredictDbTraining.remove(scratch); }
    }

    private static long readFragments(Path path, boolean legacy, SnapAtac2NativeGenome genome,
            Map<String,Integer> ids, List<String> names, SortingCollection<Fragment> sort) throws IOException {
        long rows = 0;
        try (var reader = FollowupSupport.textReader(path)) {
            String line;
            long number = 0;
            while ((line = reader.readLine()) != null) {
                number++;
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.split("\t", -1);
                if (f.length < (legacy ? 5 : 4) || f[0].isBlank() || f[3].isBlank())
                    throw new IOException("Missing fragment chromosome, interval, barcode or required multiplicity on line " + number);
                try {
                    long start = Long.parseLong(f[1]), end = Long.parseLong(f[2]);
                    if (start < 0 || end <= start || end > Long.MAX_VALUE - 4001)
                        throw new NumberFormatException("supply a nonempty zero-based half-open fragment interval");
                    long count = !legacy && (f.length < 5 || f[4].equals(".")) ? 1 : Long.parseLong(f[4]);
                    if (legacy && (count < 1 || count > 1000))
                        throw new NumberFormatException("SnapATAC2 1.99.99.3 BED score must be an integer between 1 and 1000");
                    if (count < 0 || count > 0xffff_ffffL) throw new NumberFormatException("invalid unsigned 32-bit fragment multiplicity");
                    int strand = 0;
                    if (!legacy && f.length >= 6) strand = switch (f[5]) {
                        case "." -> 0; case "+" -> 1; case "-" -> -1;
                        default -> throw new NumberFormatException("strand must be +, - or .");
                    };
                    Integer id = ids.get(f[3]);
                    if (id == null) { id = names.size(); ids.put(f[3], id); names.add(f[3]); }
                    sort.add(new Fragment(id, genome.chromosomeId(f[0]), start, end, count, strand));
                    rows++;
                } catch (NumberFormatException e) { throw new IOException("Invalid fragment line " + number + ". " + e.getMessage(), e); }
            }
        }
        return rows;
    }
}
