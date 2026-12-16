/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** One signed association per retained variant. Read and check the reference independently of LDAK. */
record MegaPrsPanel(int samples, List<Snp> variants, int reversed) {
    record Snp(String id, String a1, String a2, double centre) {}
    private record Stat(String a1, String a2, int n, double z) {}
    private static final Pattern ID = Pattern.compile("[A-Za-z0-9_:+.\\-]{1,100}");
    private static final Pattern BASE = Pattern.compile("[ACGT]");
    private static final String HEADER = "Predictor\tA1\tA2\tn\tZ";

    private static int samples(Path fam) throws IOException {
        var ids = new HashSet<String>();
        try (var in = Files.newBufferedReader(fam)) {
            for (String line; (line = in.readLine()) != null;) {
                String[] row = line.strip().split("\\s+");
                if (row.length != 6 || !ID.matcher(row[0]).matches() || !ID.matcher(row[1]).matches()
                        || !ids.add(row[0] + "\t" + row[1])) {
                    throw new IOException("Invalid six-field FAM row or duplicate FID/IID at line " + (ids.size()+1));
                }
            }
        }
        if (ids.size() < 2) throw new IOException("At least two distinct reference samples are required");
        return ids.size();
    }

    private static Map<String, Stat> associations(Path summary) throws IOException {
        var stats = new HashMap<String, Stat>();
        try (var in = FollowupSupport.textReader(summary)) {
            if (!HEADER.equals(in.readLine())) throw new IOException("Expected tab-delimited header " + HEADER);
            for (String line; (line = in.readLine()) != null;) {
                String[] r = line.split("\t", -1);
                if (r.length != 5 || !ID.matcher(r[0]).matches()) {
                    throw new IOException("Invalid summary row at line " + (stats.size()+2));
                }
                int n = positive(r[3], "sample size for " + r[0]);
                double z = number(r[4], "signed Z for " + r[0]);
                if (n < 2 || !Double.isFinite(z*z)) throw new IOException("Invalid n or Z for " + r[0]);
                if (stats.put(r[0], new Stat(r[1], r[2], n, z)) != null) {
                    throw new IOException("Duplicate summary predictor " + r[0]);
                }
            }
        }
        if (stats.isEmpty()) throw new IOException("No summary statistics");
        return stats;
    }

    static MegaPrsPanel read(Path fam, Path bim, Path bed, Path summary, Path aligned) throws IOException {
        int n = samples(fam);
        var stats = associations(summary);
        var variants = new ArrayList<Snp>(stats.size());
        byte[] packed = new byte[(n+3)/4];
        int lastChr = 0, lastBp = 0, reversed = 0;
        try (var geno = new DataInputStream(new BufferedInputStream(Files.newInputStream(bed)));
             var map = Files.newBufferedReader(bim);
             var out = Files.newBufferedWriter(aligned)) {
            if (!Arrays.equals(geno.readNBytes(3), new byte[]{108,27,1})) {
                throw new IOException("Expected a PLINK 1 variant-major BED");
            }
            out.write(HEADER + "\n");
            for (String line; (line = map.readLine()) != null;) {
                String[] r = line.strip().split("\\s+");
                if (r.length != 6) throw new IOException("Expected six BIM fields at line " + (variants.size()+1));
                String id = r[1], a = r[4], b = r[5];
                int chr = positive(r[0], "chromosome"), bp = positive(r[3], "base position");
                number(r[2], "genetic distance");
                if (chr > 22 || chr < lastChr || (chr == lastChr && bp <= lastBp)) {
                    throw new IOException("Expected strictly sorted, unique autosomal positions at " + id);
                }
                lastChr = chr;
                lastBp = bp;
                if (id.equals(".") || !BASE.matcher(a).matches() || !BASE.matcher(b).matches()
                        || a.equals(b) || Set.of("AT","TA","CG","GC").contains(a+b)) {
                    throw new IOException("Expected an identified, non-palindromic biallelic SNV at " + id);
                }
                Stat stat = stats.remove(id);
                if (stat == null) throw new IOException("Duplicate BIM predictor or missing summary for " + id);
                double z = stat.z;
                if (a.equals(stat.a2) && b.equals(stat.a1)) {
                    z = -z;
                    reversed++;
                } else if (!a.equals(stat.a1) || !b.equals(stat.a2)) {
                    throw new IOException("Allele mismatch for " + id + ". Check strand and assembly");
                }
                out.write(id + "\t" + a + "\t" + b + "\t" + stat.n + "\t" + z + "\n");
                if (geno.readNBytes(packed,0,packed.length) != packed.length) {
                    throw new IOException("Truncated BED at " + id);
                }
                int calls = 0, copies = 0;
                boolean variable = false;
                int previous = -1;
                for (int i=0; i<n; i++) {
                    int code = (packed[i/4] >>> (2*(i%4))) & 3;
                    if (code == 1) continue;
                    variable |= previous != -1 && previous != code;
                    previous = code;
                    calls++;
                    copies += code == 0 ? 2 : code == 2 ? 1 : 0;
                }
                double centre = (double)copies/calls;
                if (!variable || calls < 0.80*n || Math.min(centre, 2-centre) < 0.01) {
                    throw new IOException("Filter " + id + " in panel and summary. Require variation, MAF >= 0.005 and call rate >= 0.80");
                }
                variants.add(new Snp(id,a,b,centre));
            }
            if (geno.read() != -1) throw new IOException("Extra BED data beyond FAM/BIM dimensions");
        }
        if (!stats.isEmpty()) throw new IOException("Summary contains predictors absent from BIM, including " + stats.keySet().iterator().next());
        return new MegaPrsPanel(n, variants, reversed);
    }
}
