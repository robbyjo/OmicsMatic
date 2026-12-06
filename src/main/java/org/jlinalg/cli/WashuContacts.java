/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.omics.contact.JuicerHic8;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Hi-C and paired-anchor data retrieval for WashU browser 54.0.4. */
final class WashuContacts {
    private WashuContacts() {}

    static final String HELP = """
        washu contacts --hic FILE --region POSITION [--region2 POSITION]
            [--genome BUILD] [--normalization NONE|VC|VC_SQRT|KR|TYPE] [--bin-size auto|BP] --out NEW
        washu longrange --bed PAIRED_ANCHORS.bed[.gz] [--index FILE.tbi] --region POSITION [--genome BUILD] --out NEW
        """;
    static final String HEADER = "chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tscore\n";
    private static final JuicerHic8.Limits LIMITS = new JuicerHic8.Limits(
            Long.MAX_VALUE, 100_000_000L, Long.MAX_VALUE, 100_000_000, 128 << 20, 256 << 20, 1 << 20);

    static Set<String> options(String op) {
        return switch (op) {
            case "contacts" -> Set.of("hic", "genome", "region", "region2", "normalization", "bin-size");
            case "longrange" -> Set.of("bed", "index", "genome", "region");
            default -> Set.of();
        };
    }

    static Set<String> files(String op) {
        return switch (op) {
            case "contacts" -> Set.of("hic");
            case "longrange" -> Set.of("bed", "index");
            default -> Set.of();
        };
    }

    static Map<String,Object> run(String op, Map<String,String> options, Path products) throws IOException {
        WashuRegion first = WashuRegion.parse(FollowupSupport.required(options, "region"));
        if (op.equals("longrange")) {
            Path bed = WashuCli.file(options, "bed");
            Map<String,Object> result = options.containsKey("index")
                    ? WashuContactsBed.indexed(bed, WashuCli.file(options, "index"), first, products)
                    : WashuContactsBed.run(bed, first, products);
            var data = new LinkedHashMap<>(result);
            if (options.containsKey("genome")) data.put("declared_genome", WashuRegion.genome(options.get("genome")));
            return data;
        }
        if (!op.equals("contacts")) throw new IOException("Unknown contact operation " + op);
        WashuRegion second = options.containsKey("region2") ? WashuRegion.parse(options.get("region2")) : first;
        String norm = options.getOrDefault("normalization", "NONE");
        var warnings = new ArrayList<String>();
        var result = new LinkedHashMap<String,Object>();
        result.put("warnings", warnings);
        try (var hic = new JuicerHic8(WashuCli.file(options, "hic").toRealPath(), LIMITS);
             var output = Files.newBufferedWriter(products.resolve("contacts.tsv"))) {
            result.putAll(WashuContactsAssembly.verify(hic.header().genomeId(), hic.header().chromosomes(), options.get("genome")));
            output.write(HEADER);
            List<Integer> resolutions = hic.header().basePairResolutions();
            long width = first.end() - first.start();
            if (options.containsKey("region2")) width = Math.addExact(width, second.end() - second.start());
            int bin = resolution(resolutions, options.getOrDefault("bin-size", "auto"), width);
            var types = new LinkedHashSet<>(List.of("NONE"));
            hic.normalizations().forEach(vector -> types.add(vector.type()));
            result.put("hic_version", 8);
            result.put("available_resolutions_bp", resolutions);
            result.put("resolution_bp", bin);
            result.put("available_normalizations", List.copyOf(types));
            result.put("normalization_requested", norm);
            result.put("records", 0L);
            if (!types.contains(norm)) {
                warnings.add("The file does not advertise " + norm + ". WashU returns an empty interaction list.");
                return result;
            }
            var chromosomes = hic.header().chromosomes();
            int chr1 = chromosome(chromosomes, first.chrom()), chr2 = chromosome(chromosomes, second.chrom());
            if (chr1 < 0 || chr2 < 0) {
                warnings.add("Chromosome absent from the file. Check the assembly and chromosome labels.");
                return result;
            }
            boolean transposed = chr1 > chr2 || (chr1 == chr2 && first.start() >= second.end());
            result.put("straw_transposed_query", transposed);
            if (transposed) warnings.add("Straw transposes this query internally. WashU keeps the requested chromosome labels on the resulting matrix-order coordinates.");
            int xChr = Math.min(chr1, chr2), yChr = Math.max(chr1, chr2);
            WashuRegion x = transposed ? second : first, y = transposed ? first : second;
            var matrix = hic.matrices().stream().filter(m -> m.chromosome1() == xChr && m.chromosome2() == yChr).findFirst();
            if (matrix.isEmpty()) {
                warnings.add("No matrix is present for the chromosome pair.");
                return result;
            }
            var zoom = matrix.get().zooms().stream().filter(z -> z.unit().equals("BP") && z.binSize() == bin).findFirst()
                    .orElseThrow(() -> new IOException("No BP data at " + bin + " for the selected chromosome pair"));
            var blocks = selectedBlocks(zoom, x, y);
            long[] v1 = null, v2 = null;
            if (!norm.equals("NONE") && !blocks.isEmpty()) {
                v1 = vector(hic, norm, xChr, bin);
                v2 = xChr == yChr ? v1 : vector(hic, norm, yChr, bin);
                if (v1 == null || v2 == null) warnings.add("Normalization " + norm
                        + " is unavailable for this matrix and resolution. Straw returns raw counts.");
            }
            result.put("normalization_applied", blocks.isEmpty() ? "no blocks" : v1 != null && v2 != null ? norm : "NONE");
            result.put("blocks_queried", blocks.size());
            result.put("records", emit(hic, zoom, blocks, x, y, first.chrom(), second.chrom(), v1, v2, output));
        }
        return result;
    }

    static int resolution(List<Integer> sizes, String requested, long width) throws IOException {
        if (sizes.isEmpty()) throw new IOException("No BP resolutions listed");
        if (requested.equalsIgnoreCase("auto") || requested.equals("0")) {
            for (int size : sizes) if (50L * size < width) return size;
            return sizes.get(sizes.size() - 1);
        }
        double target = Double.parseDouble(requested);
        if (!Double.isFinite(target) || target <= 0) throw new IOException("Select auto or a positive bin size in base pairs");
        int closest = sizes.get(0);
        for (int size : sizes) if (Math.abs(size - target) < Math.abs(closest - target)) closest = size;
        return closest;
    }

    private static int chromosome(List<JuicerHic8.Chromosome> chromosomes, String input) {
        int exact = -1, alias = -1;
        for (var chr : chromosomes) {
            String name = chr.name();
            if (name.equals(input)) exact = chr.index();
            String alternate = name.startsWith("chr") ? name.substring(3) : name.equals("MT") ? "chrM" : "chr" + name;
            if (alternate.equals(input)) alias = chr.index();
        }
        return alias >= 0 ? alias : exact;
    }

    private static long[] vector(JuicerHic8 hic, String type, int chromosome, int bin) throws IOException {
        for (var v : hic.normalizations()) {
            if (v.chromosome() == chromosome && v.binSize() == bin && v.unit().equals("BP") && v.type().equals(type))
                return hic.readNormalizationBits(v);
        }
        return null;
    }

    private record Positioned(JuicerHic8.Block block, long row, long col) {}
    static List<JuicerHic8.Block> selectedBlocks(JuicerHic8.Zoom zoom, WashuRegion x, WashuRegion y) {
        // The original floors (end / binsize - 1) / blockBinCount even for unaligned endpoints.
        long span = (long)zoom.binSize() * zoom.blockBinCount();
        long col1 = x.start() / span, col2 = Math.floorDiv(x.end() - zoom.binSize(), span);
        long row1 = y.start() / span, row2 = Math.floorDiv(y.end() - zoom.binSize(), span);
        var selected = new ArrayList<Positioned>();
        for (var block : zoom.blocks()) {
            long row = block.number() / zoom.blockColumnCount(), col = block.number() % zoom.blockColumnCount();
            boolean direct = row >= row1 && row <= row2 && col >= col1 && col <= col2;
            boolean mirror = zoom.chromosome1() == zoom.chromosome2() && row > col &&
                    col >= row1 && col <= row2 && row >= col1 && row <= col2;
            if (mirror) selected.add(new Positioned(block, col, row));
            else if (direct) selected.add(new Positioned(block, row, col));
        }
        selected.sort(Comparator.comparingLong(Positioned::row).thenComparingLong(Positioned::col));
        return selected.stream().map(Positioned::block).toList();
    }

    private static long emit(JuicerHic8 hic, JuicerHic8.Zoom zoom, List<JuicerHic8.Block> blocks,
                             WashuRegion x, WashuRegion y, String label1, String label2,
                             long[] v1, long[] v2, BufferedWriter out) throws IOException {
        int bin = zoom.binSize();
        long[] rows = {0};
        hic.visitBlocks(zoom, blocks, (i, j, raw) -> {
            long a = (long)i * bin, b = (long)j * bin;
            if (a < x.start() || a >= x.end() || b < y.start() || b >= y.end()) return;
            double score = Float.intBitsToFloat(raw);
            if (v1 != null && v2 != null) {
                if (i < 0 || i >= v1.length || j < 0 || j >= v2.length) return;
                double divisor = Double.longBitsToDouble(v1[i]) * Double.longBitsToDouble(v2[j]);
                if (divisor == 0 || Double.isNaN(divisor)) return;
                score /= divisor;
            }
            row(out, label1, a, a + bin, label2, b, b + bin, score);
            rows[0]++;
        });
        return rows[0];
    }

    static void row(BufferedWriter out, String chr1, long start1, long end1, String chr2, long start2, long end2, double score) throws IOException {
        out.write(chr1 + "\t" + start1 + "\t" + end1 + "\t" + chr2 + "\t" + start2 + "\t" + end2 + "\t" + score + "\n");
    }
}
