/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.util.*;

/** Exact haplotype-slice seeds followed by two-sided extension on phased human data. */
final class ClassicGermlineCaller {
    record Settings(int bits, double minLength, int errHom, int errHet,
                    boolean haplotypeExtension, boolean haploid) {}
    private record Slice(BitSet first, BitSet second, BitSet heterozygous) {}
    private record Unit(String family, String id, Slice[] slices) {}

    final ClassicGermlineInput input;
    final Settings settings;
    final BufferedWriter raw, table;
    final int slices;
    private final List<Unit> units = new ArrayList<>();
    long segments, physicalLengths, paddedCounts;

    ClassicGermlineCaller(ClassicGermlineInput input, Settings settings, BufferedWriter raw, BufferedWriter table) {
        this.input = input;
        this.settings = settings;
        this.raw = raw;
        this.table = table;
        slices = 1 + (input.markers.size() - 1) / settings.bits();
        for (var person : input.people) {
            if (settings.haploid()) {
                addUnit(person.family(), person.id() + ".0", person.first(), person.first());
                addUnit(person.family(), person.id() + ".1", person.second(), person.second());
            } else addUnit(person.family(), person.id(), person.first(), person.second());
        }
    }

    private void addUnit(String family, String id, BitSet a, BitSet b) {
        Slice[] values = new Slice[slices];
        for (int w = 0; w < slices; w++) {
            int lo = w * settings.bits();
            int hi = (int)Math.min(input.markers.size(), (long)lo + settings.bits());
            BitSet first = a.get(lo, hi), second = b.get(lo, hi);
            values[w] = new Slice(first, second, difference(first, second));
        }
        units.add(new Unit(family, id, values));
    }

    private static BitSet difference(BitSet a, BitSet b) {
        BitSet diff = (BitSet)a.clone();
        diff.xor(b);
        return diff;
    }

    private static BitSet oppositeHomozygotes(Slice a, Slice b) {
        BitSet diff = difference(a.first(), b.first());
        diff.andNot(a.heterozygous());
        diff.andNot(b.heterozygous());
        return diff;
    }

    private boolean similar(Slice a, Slice b) {
        int tolerance = settings.errHom();
        if (difference(a.first(), b.first()).cardinality() <= tolerance) return true;
        if (settings.haploid()) return false;
        if (difference(a.first(), b.second()).cardinality() <= tolerance
                || difference(a.second(), b.first()).cardinality() <= tolerance
                || difference(a.second(), b.second()).cardinality() <= tolerance) return true;
        return !settings.haplotypeExtension() && oppositeHomozygotes(a, b).cardinality() <= settings.errHet();
    }

    void run() throws IOException {
        table.write(ClassicGermlineOriginal.HEADER);
        table.newLine();
        Map<Long,Integer> coveredThrough = new HashMap<>();
        // The final slice can extend an interval. It never seeds a match, even when complete.
        for (int w = 0; w < slices - 1; w++) {
            Map<BitSet,List<Integer>> seeds = new HashMap<>();
            for (int i = 0; i < units.size(); i++) {
                Slice current = units.get(i).slices()[w];
                addSeed(seeds, coveredThrough, current.first(), i, w);
                if (!current.heterozygous().isEmpty()) addSeed(seeds, coveredThrough, current.second(), i, w);
            }
        }
    }

    private void addSeed(Map<BitSet,List<Integer>> seeds, Map<Long,Integer> coveredThrough,
                         BitSet haplotype, int right, int w) throws IOException {
        List<Integer> partners = seeds.computeIfAbsent(haplotype, unused -> new ArrayList<>());
        Unit b = units.get(right);
        for (int left : partners) {
            long key = ((long)left << 32) | right;
            if (coveredThrough.getOrDefault(key, -1) >= w) continue;
            Unit a = units.get(left);
            int first = w, last = w;
            while (first > 0 && similar(a.slices()[first - 1], b.slices()[first - 1])) first--;
            while (last < slices - 2 && similar(a.slices()[last + 1], b.slices()[last + 1])) last++;
            coveredThrough.put(key, last);
            output(a, b, first, last);
        }
        partners.add(right);
    }

    // The original checks the shortest matching prefix across haplotype pairings.
    private int tail(Slice a, Slice b) {
        if (!settings.haploid() && !settings.haplotypeExtension()) return prefix(oppositeHomozygotes(a, b));
        int n = prefix(difference(a.first(), b.first()));
        if (settings.haploid()) return n;
        n = Math.min(n, prefix(difference(a.first(), b.second())));
        n = Math.min(n, prefix(difference(a.second(), b.first())));
        return Math.min(n, prefix(difference(a.second(), b.second())));
    }

    private int prefix(BitSet mismatch) {
        int i = mismatch.nextSetBit(0);
        return i >= 0 ? i : settings.bits() - 1;
    }

    private void output(Unit a, Unit b, int first, int last) throws IOException {
        int start = first * settings.bits();
        long stop = (long)(last + 1) * settings.bits() - 1;
        if (last == slices - 2) stop += tail(a.slices()[last + 1], b.slices()[last + 1]);
        var lo = input.markers.get(start);
        var hi = input.markers.get((int)Math.min(stop, input.markers.size() - 1));
        boolean genetic = lo.cm() > 0 && hi.cm() > 0;
        float length = genetic ? hi.cm() - lo.cm() : (hi.bp() - lo.bp()) / 1_000_000f;
        if (length < settings.minLength()) return;
        long mismatches = 0;
        for (int w = first; w <= last; w++) mismatches += oppositeHomozygotes(a.slices()[w], b.slices()[w]).cardinality();
        long allowed = (long)settings.errHom() + settings.errHet();
        String[] fields = {a.family(), a.id(), b.family(), b.id(), input.chromosome,
                Long.toString(lo.bp()), Long.toString(hi.bp()), lo.id(), hi.id(), Long.toString(stop - start + 1),
                new BigDecimal((double)length).setScale(3, RoundingMode.HALF_EVEN).toPlainString(), genetic ? "cM" : "MB",
                Long.toString(mismatches), a.slices()[last].heterozygous().cardinality() <= allowed ? "1" : "0",
                b.slices()[last].heterozygous().cardinality() <= allowed ? "1" : "0"};
        table.write(String.join("\t", fields));
        table.newLine();
        for (int i = 0; i < fields.length; i++) {
            if (i > 0) raw.write(i == 1 || i == 3 || i == 6 || i == 8 ? ' ' : '\t');
            raw.write(fields[i]);
        }
        raw.newLine();
        segments++;
        if (!genetic) physicalLengths++;
        if (stop >= input.markers.size()) paddedCounts++;
    }
}
