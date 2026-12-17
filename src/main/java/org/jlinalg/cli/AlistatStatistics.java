/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.Writer;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.Path;
import java.util.List;
import org.jlinalg.sequence.MafftSequences;

/** Exhaustive SQUID Alistat statistics on an existing rectangular matrix. */
final class AlistatStatistics {
    private final Writer summaries, members, pairs;

    AlistatStatistics(Writer summaries, Writer members, Writer pairs) throws IOException {
        this.summaries = summaries;
        this.members = members;
        this.pairs = pairs;
        summaries.write("family\tstatus\tsequences\ttotal_residues\tsmallest\tlargest\taverage_length\talignment_length"
                +"\tpair_count\taverage_identity_pct\tmost_related_pair_pct\tmost_unrelated_pair_pct\tmost_distant_seq_pct\n");
        members.write("family\tindex\tid\tlength\tbest_pct\tbest_id\tworst_pct\tworst_id\tmost_distant\n");
        if (pairs != null) pairs.write("family\ti\tj\tid_i\tid_j\tidentical\tdenominator\tidentity\n");
    }

    private static final class Member {
        final String name;
        final byte[] cells;
        final int size;
        float best = -1, worst = 2;
        String bestId, worstId;

        Member(MafftSequences.Row row) {
            name = row.taxon();
            cells = new byte[row.sequence().length()];
            int length = 0;
            for (int i = 0; i < cells.length; i++) {
                char c = row.sequence().charAt(i);
                if (c == '-' || c == '.' || c == '_' || c == '~') continue;
                cells[i] = (byte) Character.toUpperCase(c);
                length++;
            }
            size = length;
        }

        // Partners arrive in input order. Keep the first on ties, even at 0 and 1.
        void observe(float score, String partner) {
            if (score > best) { best = score; bestId = partner; }
            if (score < worst) { worst = score; worstId = partner; }
        }
    }

    private static String rounded(double x, int digits) {
        // Match printf on the exact binary value, including halfway ties.
        return new BigDecimal(x).setScale(digits, RoundingMode.HALF_EVEN).toPlainString();
    }

    private static void write(Writer out, Object... data) throws IOException {
        for (int i = 0; i < data.length; i++) {
            if (i != 0) out.write('\t');
            out.write(data[i].toString());
        }
        out.write('\n');
    }

    private static Member[] read(Path input) throws IOException {
        var data = MafftSequences.readFasta(FollowupSupport.textReader(input),
                MafftSequences.Alphabet.PROTEIN, MafftSequences.Symbols.ANY_PRINTABLE,
                MafftSequences.Headers.FIRST_FIELD, MafftSequences.Layout.ALIGNMENT,
                MafftSequences.Gaps.ALLOW, MafftSequences.Limits.defaults(), () -> {});
        return data.rows().stream().map(Member::new).toArray(Member[]::new);
    }

    boolean summarize(String family, Path input, List<String> warnings) throws IOException {
        Member[] rows = read(input);
        int n = rows.length, columns = rows[0].cells.length;
        int min = columns, max = 0, empty = 0;
        long total = 0, count = (long)n*(n-1)/2;
        for (Member row : rows) {
            min = Math.min(min, row.size);
            max = Math.max(max, row.size);
            if (row.size == 0) empty++;
            total += row.size;
        }
        String average = rounded((float)total/n, 1);
        if (empty > 0) warnings.add(family+" has "+empty+" gap-only rows. Pairs with a zero denominator score zero. Review lengths.");
        if (n == 1) {
            warnings.add("NO_RESULT for "+family+". A single row cannot define a pair. Supply at least two rows for identity statistics.");
            write(summaries, family, "NO_RESULT", n, total, min, max, average, columns, 0, "NA","NA","NA","NA");
            write(members, family, 1, rows[0].name, total, "NA","NA","NA","NA","NA");
            return false;
        }

        // Match the original lower-triangle order and float accumulator.
        // Only extrema and partner names need to persist between pairs.
        float sum = 0;
        double preciseSum = 0;
        for (int j = 1; j < n; j++) {
            Member right = rows[j];
            for (int i = 0; i < j; i++) {
                Member left = rows[i];
                int denominator = Math.min(left.size, right.size);
                int same = 0;
                for (int k = 0; k < columns; k++)
                    if (left.cells[k] != 0 && left.cells[k] == right.cells[k]) same++;
                float identity = denominator == 0 ? 0 : (float)same / denominator;
                sum += identity;
                preciseSum += identity;
                left.observe(identity, right.name);
                right.observe(identity, left.name);
                if (pairs != null)
                    write(pairs, family, i+1, j+1, left.name, right.name, same, denominator, rounded(identity, 3));
            }
        }
        float high = 0, low = 1, distant = 1;
        for (Member row : rows) {
            high = Math.max(high, row.best);
            low = Math.min(low, row.worst);
            distant = Math.min(distant, row.best);
        }
        for (int i = 0; i < n; i++) {
            Member row = rows[i];
            write(members, family, i+1, row.name, row.size, rounded(100.0*row.best, 1), row.bestId,
                    rounded(100.0*row.worst, 1), row.worstId, row.best == distant);
        }
        String mean = rounded(100.0*(sum/(float)count), 0);
        String check = rounded(100.0*(preciseSum/count), 0);
        if (!mean.equals(check))
            warnings.add(family+" has a precision-sensitive average. Alistat reports "+mean+
                    "% while a double-precision sum of the same pair scores gives "+check+"%. Review the pairs.");
        write(summaries, family, "completed", n, total, min, max, average, columns, count, mean,
                rounded(100.0*high, 0), rounded(100.0*low, 0), rounded(100.0*distant, 0));
        return true;
    }
}
