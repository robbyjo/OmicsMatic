/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.HardyWeinberg;
import org.jlinalg.cli.SniparModel.Marker;

/** BED hard calls, KING full siblings and two-stage marker QC. */
final class SniparData {
    private SniparData() {}

    record Pair(String id1, String id2) {}
    record Samples(List<Pair> pairs, int[] famRows, int[] expanded, Map<String,Integer> indices) {}

    static List<Pair> readPairs(Path king) throws IOException {
        List<Pair> pairs = new ArrayList<>();
        Set<Pair> seen = new HashSet<>();
        try (var reader = FollowupSupport.textReader(king)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty KING file");
            var fields = Arrays.asList(header.strip().split("\\s+"));
            int a = fields.indexOf("ID1"), b = fields.indexOf("ID2"), type = fields.indexOf("InfType");
            if (Math.min(a,Math.min(b,type)) < 0 || new HashSet<>(fields).size() != fields.size())
                throw new IOException("Supply a KING header with unique columns ID1, ID2 and InfType");
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] row = line.strip().split("\\s+");
                if (row.length != fields.size()) throw new IOException("Inconsistent KING column count");
                if (!row[type].equals("FS")) continue;
                String x = row[a], y = row[b];
                if (x.equals(y) || !seen.add(x.compareTo(y)<0 ? new Pair(x,y) : new Pair(y,x)))
                    throw new IOException("Self or duplicate KING full-sibling pair " + x + " " + y);
                pairs.add(new Pair(x,y));
            }
        }
        if (pairs.isEmpty()) throw new IOException("KING input needs full siblings marked FS in InfType");
        return pairs;
    }

    static Samples match(List<Pair> king, List<PlinkBedDataset.Sample> samples) throws IOException {
        Map<String,Integer> fam = new HashMap<>();
        for (int i = 0; i < samples.size(); i++) {
            String id = samples.get(i).individualId();
            if (fam.put(id,i) != null) throw new IOException("Resolve ambiguous IID in FAM " + id);
        }
        List<Pair> pairs = king.stream().filter(p -> fam.containsKey(p.id1) && fam.containsKey(p.id2)).toList();
        if (pairs.isEmpty()) throw new IOException("No complete KING full-sibling pairs. Check FAM IIDs");
        // Keep one copy of each genotype. The snipar BED reader uses a row
        // per pair member, including repeated siblings, in sorted FAM order.
        int[] expanded = new int[2*pairs.size()];
        int cursor = 0;
        for (Pair p : pairs) {
            expanded[cursor++] = fam.get(p.id1);
            expanded[cursor++] = fam.get(p.id2);
        }
        Arrays.sort(expanded);
        int[] rows = Arrays.stream(expanded).distinct().toArray();
        Map<String,Integer> indices = new HashMap<>();
        for (int i = 0; i < rows.length; i++) indices.put(samples.get(rows[i]).individualId(),i);
        int k = 0;
        for (int i = 0; i < expanded.length; i++) {
            if (expanded[i] != rows[k]) k++;
            expanded[i] = k;
        }
        return new Samples(pairs,rows,expanded,indices);
    }

    private static final byte[] DOSAGE = {2,-1,1,0};

    private static byte dosage(byte[] packed, int row) {
        return DOSAGE[(packed[row/4] >>> (2*(row%4))) & 3];
    }

    static boolean studyQc(byte[] packed, int size) {
        int[] counts = new int[3];
        for (int i = 0; i < size; i++) {
            int d = dosage(packed,i);
            if (d >= 0) counts[d]++;
        }
        int called = counts[0]+counts[1]+counts[2];
        int minor = counts[1] + 2*Math.min(counts[0],counts[2]);
        return called > 0 && (size-called)*100 <= size && minor*10 >= called
                && HardyWeinberg.exactStrict(counts[0],counts[1],counts[2]) >= 1e-4;
    }

    static int chromosome(String value) {
        if (!value.matches("[1-9]|1[0-9]|2[0-2]"))
            throw new IllegalArgumentException("Use autosomes numbered 1 through 22, found " + value);
        return Integer.parseInt(value);
    }

    static final class Block {
        final int chromosome;
        final List<Marker> markers = new ArrayList<>();
        private final Set<String> ids = new HashSet<>();
        private double lastCm;
        private long lastBp;
        int studyFiltered, siblingFiltered;

        Block(int chromosome) { this.chromosome = chromosome; }

        void add(String[] bim, byte[] packed, Samples samples, int sampleCount, boolean applyQc) throws IOException {
            String id = bim[1];
            double cm = Double.parseDouble(bim[2]);
            long bp = Long.parseLong(bim[3]);
            if (!Double.isFinite(cm) || cm < lastCm || cm > 5000 || bp < lastBp || bp < 1)
                throw new IOException("Check sorted positive bp and nondecreasing BIM cM in [0,5000] at " + id);
            lastBp = bp;
            lastCm = cm;
            if (!ids.add(id) || id.equals(".") || bim[4].equalsIgnoreCase(bim[5])
                    || Set.of(".","0").contains(bim[4]) || Set.of(".","0").contains(bim[5]))
                throw new IOException("Use unique marker IDs and two resolved alleles at " + id);
            if (applyQc && !studyQc(packed,sampleCount)) {
                studyFiltered++;
                return;
            }
            byte[] calls = new byte[samples.famRows.length];
            for (int i = 0; i < calls.length; i++) calls[i] = dosage(packed,samples.famRows[i]);
            int called = 0, alleles = 0;
            for (int i : samples.expanded) {
                if (calls[i] < 0) continue;
                called++;
                alleles += calls[i];
            }
            double f = alleles/(2.0*called);
            if (!(f > 0.01 && f < 0.99) || 100L*(samples.expanded.length-called) >= 5L*samples.expanded.length) {
                siblingFiltered++;
                return;
            }
            if ((markers.size()+1L)*(calls.length+512L) > Runtime.getRuntime().maxMemory()/2)
                throw new IOException("Chromosome " + chromosome + " exceeds the heap budget. Increase Java -Xmx");
            markers.add(new Marker(id,bp,cm,calls,f));
        }

        void check() throws IOException {
            if (markers.size() < 2)
                throw new IOException("Need at least two retained SNPs on chromosome " + chromosome + ". Review QC");
            Marker first = markers.get(0), last = markers.get(markers.size()-1);
            if (first.cm() == last.cm())
                throw new VariantScoreAnalysis.Unavailable("Provide a nonconstant genetic map in BIM column 3 (cM) on chromosome " + chromosome);
            if (first.bp() == last.bp())
                throw new IOException("Need distinct retained base positions on chromosome " + chromosome);
        }
    }
}
