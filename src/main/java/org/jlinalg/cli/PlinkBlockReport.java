/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import java.util.regex.Pattern;

/** Check both PLINK reports against the ordered marker map without storing an entire genome's BIM. */
final class PlinkBlockReport {
    private PlinkBlockReport() {}
    private static final Pattern SPACE = Pattern.compile("[ \t]+");
    private static final Pattern PIPE = Pattern.compile("\\|");
    private static final String[] HEADER = {"CHR","BP1","BP2","KB","NSNPS","SNPS"};
    private static final Set<String> NON_AUTO = Set.of("0","23","24","25","26","X","Y","XY","MT");

    private static int positive(String value, String label) throws IOException {
        try {
            int n = Integer.parseInt(value);
            if (n > 0 && Integer.toString(n).equals(value)) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Check positive integer " + label);
    }

    private static int chr(String token) throws IOException {
        int c = positive(token,"chromosome");
        if (c > 22) throw new IOException("Only autosomes 1 through 22 are supported");
        return c;
    }

    private static void checkKb(String token, int bp) throws IOException {
        // KB has up to six significant digits. Use integer coordinates for all ranks.
        try {
            BigDecimal given = new BigDecimal(token);
            BigDecimal exact = BigDecimal.valueOf(bp,3);
            BigDecimal unit = BigDecimal.ONE.scaleByPowerOfTen(exact.precision() - exact.scale() - 6);
            if (given.signum() > 0 && given.scale() >= -7 && given.scale() <= 12
                    && given.stripTrailingZeros().precision() <= 6
                    && given.subtract(exact).abs().multiply(BigDecimal.valueOf(2)).compareTo(unit) <= 0) return;
        } catch (NumberFormatException | ArithmeticException ignored) { }
        throw new IOException("KB disagrees with inclusive block length " + bp + " bp");
    }

    private static final class Bim {
        final BufferedReader rows;
        final Set<String> matched = new HashSet<>();
        final Set<Integer> seen = new TreeSet<>();
        int previousChr, previousBp;
        Bim(BufferedReader rows) { this.rows = rows; }

        // Blocks and their members follow input order. Other markers may have failed filters.
        int advance(String id, int chromosome) throws IOException {
            for (String line; (line = rows.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] f = SPACE.split(line.strip(),7);
                if (f.length != 6) throw new IOException("Require six BIM columns");
                if (matched.contains(f[1])) throw new IOException("Duplicate block ID in BIM " + f[1]);
                if (NON_AUTO.contains(f[0])) continue;
                int c = chr(f[0]), bp = positive(f[3],"BIM position");
                if (c == previousChr ? bp < previousBp : !seen.add(c))
                    throw new IOException("Group BIM chromosomes and sort by position within each chromosome");
                previousChr = c;
                previousBp = bp;
                if (!f[1].equals(id)) continue;
                if (c != chromosome) throw new IOException("Chromosome mismatch for " + id);
                matched.add(id);
                return bp;
            }
            if (id != null) throw new IOException("Marker absent, reused or out of BIM order " + id);
            return 0;
        }
    }

    static void read(Path prefix, Path bim, Set<String> eligible, Path targets, String region, Path dir,
                     Map<String,Object> manifest, List<String> warnings) throws IOException {
        var locus = region == null ? null : new PlinkBlockRegion(region);
        int[] lengths = new int[1024];
        int n = 0;
        var chromosomes = new TreeSet<Integer>();
        try (var input = Files.newBufferedReader(bim);
             var ids = Files.newBufferedReader(Path.of(prefix+".blocks"));
             var details = Files.newBufferedReader(Path.of(prefix+".blocks.det"));
             var out = Files.newBufferedWriter(dir.resolve("blocks.tsv"))) {
            Bim map = new Bim(input);
            String header = details.readLine();
            if (header == null || !Arrays.equals(HEADER,SPACE.split(header.strip())))
                throw new IOException("Require PLINK .blocks.det header CHR BP1 BP2 KB NSNPS SNPS");
            out.write("BLOCK\tCHR\tBP1\tBP2\tLENGTH_BP\tNSNPS\tSNPS\n");
            for (String line; (line = details.readLine()) != null;) {
                String[] f = SPACE.split(line.strip(),7);
                if (f.length != 6) throw new IOException("Expected six block fields");
                int c = chr(f[0]), start = positive(f[1],"BP1"), end = positive(f[2],"BP2");
                if (start > end) throw new IOException("Reversed block");
                int length = end - start + 1;
                checkKb(f[3],length);
                int count = positive(f[4],"NSNPS");
                String[] names = PIPE.split(f[5],-1);
                String raw = ids.readLine();
                if (raw == null) throw new IOException("Missing .blocks row");
                String[] fields = SPACE.split(raw.strip());
                if (count < 2 || names.length != count || fields.length != count+1 || !fields[0].equals("*"))
                    throw new IOException("Inconsistent .blocks entry or NSNPS");
                for (int i=0; i<count; ++i) {
                    String id = names[i];
                    if (id.isEmpty() || id.equals(".") || !id.equals(fields[i+1])
                            || eligible != null && !eligible.contains(id))
                        throw new IOException("Unexpected marker or inconsistent block membership " + id);
                    int position = map.advance(id,c);
                    if (i == 0 && position != start || i == count-1 && position != end)
                        throw new IOException("Block endpoints differ from the BIM at " + id);
                }
                if (n == lengths.length) lengths = Arrays.copyOf(lengths,2*n);
                lengths[n++] = length;
                chromosomes.add(c);
                out.write(n+"\t"+c+"\t"+start+"\t"+end+"\t"+length+"\t"+count+"\t"+f[5]+"\n");
                if (locus != null) locus.observe(n,c,start,end);
            }
            if (ids.readLine() != null) throw new IOException("Extra .blocks row");
            map.advance(null,0);
            if (map.seen.isEmpty()) throw new IOException("BIM has no autosomes");
            manifest.put("bim_chromosomes",List.copyOf(map.seen));
            manifest.put("block_markers",map.matched.size());
        }
        manifest.put("block_chromosomes",List.copyOf(chromosomes));
        warnings.add("WARNING. Ranks describe only the supplied population and blocks. Verify coverage of all autosomes, "
                + "the cohort and filtering before using a genome-wide interpretation.");
        lengths = Arrays.copyOf(lengths,n);
        PlinkBlockLengths.write(lengths,targets,dir,manifest,warnings);
        if (locus != null) locus.write(lengths,dir,manifest,warnings);
    }
}
