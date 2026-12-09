/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.*;
import static org.jlinalg.cli.Germline2Input.Word;

/** GERMLINE2 v1.0 text segment caller. See META-INF/licenses/GERMLINE2-MIT.txt. */
final class Germline2Caller {
    record Options(float minCm, int gaps, float maf, int dynamic, float skip, boolean haploid) {}
    private static final int READ_AHEAD = 10;
    private static final MathContext SIX_DIGITS = new MathContext(6, RoundingMode.HALF_EVEN);
    private final Germline2Input panel;
    private final Options opts;
    private final BufferedWriter table, match;
    private final int unitCount;
    private final Map<Long,Segment> active = new HashMap<>();
    private final ArrayList<Word> buffer = new ArrayList<>(READ_AHEAD);
    long words, skippedWords, seedPairs, segments, selfSegments, wrappedGaps;

    private static final class Segment {
        final int firstWord;
        final long firstBp;
        final double firstCm;
        int lastWord;
        long lastBp;
        double lastCm;
        long gaps;
        Segment(Word start, Word end) {
            firstWord = start.number(); firstBp = start.firstBp(); firstCm = start.firstCm();
            endAt(end);
        }
        void endAt(Word end) {
            lastWord = end.number(); lastBp = end.lastBp(); lastCm = end.lastCm();
        }
    }

    Germline2Caller(Germline2Input panel, Options opts, BufferedWriter table, BufferedWriter match) {
        this.panel = panel;
        this.opts = opts;
        this.table = table;
        this.match = match;
        unitCount = opts.haploid ? Math.multiplyExact(2,panel.sampleIds.size()) : panel.sampleIds.size();
    }

    void run() throws IOException {
        table.write("id1\tid2\tstart_bp\tend_bp\tlength_cm\twords\tgaps\n");
        boolean eof = false;
        while (true) {
            while (!eof && buffer.size() < READ_AHEAD) {
                Word next = panel.nextWord(opts.maf);
                if (next == null) eof = true;
                else buffer.add(next);
            }
            if (buffer.isEmpty()) break;
            Word current = buffer.get(0);
            Map<Long,List<Integer>> seeds = new HashMap<>();
            for (int hap=0; hap<current.haplotypes().length; hap++)
                seeds.computeIfAbsent(current.haplotypes()[hap], k -> new ArrayList<>()).add(hap);
            if ((float) seeds.size() / current.haplotypes().length > opts.skip) {
                for (List<Integer> ids : seeds.values()) extend(ids,0);
                expire(current);
            } else {
                skippedWords++;
                // A skipped word resets even an interval previously extended farther by dynamic seeding.
                for (Segment s : active.values()) s.endAt(current);
            }
            buffer.remove(0);
            words++;
        }
        for (var entry : active.entrySet()) emit(entry.getKey(),entry.getValue());
    }

    private void extend(List<Integer> haplotypes, int offset) {
        Word end = buffer.get(offset);
        if (opts.dynamic > 0 && haplotypes.size() > opts.dynamic && offset+1 < buffer.size()) {
            Map<Long,List<Integer>> children = new HashMap<>();
            long[] next = buffer.get(offset+1).haplotypes();
            for (int hap : haplotypes) children.computeIfAbsent(next[hap], k -> new ArrayList<>()).add(hap);
            for (List<Integer> group : children.values()) extend(group,offset+1);
            return;
        }
        Word start = buffer.get(0);
        for (int j=1; j<haplotypes.size(); j++) {
            int b = unit(haplotypes.get(j));
            for (int i=0; i<j; i++) {
                int a = unit(haplotypes.get(i));
                long key = (long)Math.min(a,b)*unitCount + Math.max(a,b);
                Segment segment = active.get(key);
                if (segment == null) active.put(key,new Segment(start,end));
                else if (segment.lastWord < end.number()) segment.endAt(end);
                seedPairs++;
            }
        }
    }

    private int unit(int hap) { return opts.haploid ? hap : hap/2; }

    private void expire(Word current) throws IOException {
        Iterator<Map.Entry<Long,Segment>> iterator = active.entrySet().iterator();
        while (iterator.hasNext()) {
            var entry = iterator.next();
            Segment segment = entry.getValue();
            int age = current.number() - segment.lastWord;
            if (age > opts.gaps) {
                emit(entry.getKey(),segment);
                iterator.remove();
            } else if (age > 0) segment.gaps++;
        }
    }

    private String id(int unit) {
        if (!opts.haploid) return panel.sampleIds.get(unit);
        return panel.sampleIds.get(unit/2) + "." + (unit%2);
    }

    private void emit(long key, Segment segment) throws IOException {
        double cm = segment.lastCm-segment.firstCm;
        if (cm < opts.minCm) return;
        int first = (int)(key/unitCount), second = (int)(key%unitCount);
        // The source subtracts the gap setting from an unsigned counter at every emission, including EOF.
        long rawGaps = (segment.gaps - opts.gaps) & 0xffffffffL;
        if (segment.gaps < opts.gaps) wrappedGaps++;
        if (first == second) selfSegments++;
        segments++;
        String line = id(first) + "\t" + id(second) + "\t" + segment.firstBp + "\t" + segment.lastBp
                + "\t" + distanceText(cm) + "\t" + (segment.lastWord-segment.firstWord+1) + "\t" + rawGaps + "\n";
        match.write(line);
        table.write(line);
    }

    /** Decimal form used by default-precision C++ defaultfloat. */
    static String distanceText(double cm) {
        if (cm == 0) return "0";
        BigDecimal rounded = new BigDecimal(cm,SIX_DIGITS).stripTrailingZeros();
        int exponent = rounded.precision()-rounded.scale()-1;
        if (exponent >= -4 && exponent < 6) return rounded.toPlainString();
        return rounded.movePointLeft(exponent).stripTrailingZeros().toPlainString() + "e"
                + (exponent < 0 ? "-" : "+") + (Math.abs(exponent) < 10 ? "0" : "") + Math.abs(exponent);
    }
}
