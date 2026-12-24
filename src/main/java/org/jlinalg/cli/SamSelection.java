/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMRecord;
import java.util.List;
import java.util.Map;
import java.util.function.Predicate;
import static org.jlinalg.cli.FollowupSupport.integer;

/** Record-local SAMtools 1.24 view predicates. Region checks remain dictionary-specific. */
record SamSelection(int minimum, Integer exact, int length, int require, int exclude,
                    int any, int all) implements Predicate<SAMRecord> {
    static SamSelection parse(Map<String,String> options) {
        if (options.containsKey("exact-mapq") && options.containsKey("min-mapq"))
            throw new IllegalArgumentException("Choose either --exact-mapq or --min-mapq");
        return new SamSelection(integer(options,"min-mapq",0,0,255),
                options.containsKey("exact-mapq") ? integer(options,"exact-mapq",0,0,255) : null,
                integer(options,"min-query-length",0,0,Integer.MAX_VALUE),
                integer(options,"require-flags",0,0,4095),integer(options,"exclude-flags",0,0,4095),
                integer(options,"require-any-flags",0,0,4095),integer(options,"exclude-all-flags",0,0,4095));
    }

    @Override public boolean test(SAMRecord r) {
        int flags = r.getFlags(), mq = r.getMappingQuality();
        if (mq < minimum || (exact != null && mq != exact)
                || (flags & require) != require || (flags & exclude) != 0
                || (any != 0 && (flags & any) == 0) || (all != 0 && (flags & all) == all))
            return false;
        if (length == 0) return true;
        // Like samtools view -m, include hard clips and ignore the SEQ field.
        long bases = 0;
        for (var op : r.getCigar()) {
            var code = op.getOperator();
            if (code.consumesReadBases() || code == CigarOperator.H) bases += op.getLength();
        }
        return bases >= length;
    }

    void addViewArguments(List<String> args) {
        args.addAll(List.of("-q",Integer.toString(minimum),"-f",Integer.toString(require),"-F",Integer.toString(exclude)));
        if (exact != null) args.addAll(List.of("-e","mapq == "+exact));
        if (length > 0) args.addAll(List.of("-m",Integer.toString(length)));
        if (any != 0) args.addAll(List.of("--rf",Integer.toString(any)));
        if (all != 0) args.addAll(List.of("-G",Integer.toString(all)));
    }
}
