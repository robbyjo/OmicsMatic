/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.MaxQuantRollup.NAMES;
import org.jlinalg.cli.MaxQuantRollup.Signal;

/** Contribution of evidence with and without listed MS/MS IDs, before and after peptide selection. */
final class MaxQuantEvidence {
    private MaxQuantEvidence() {}

    enum Policy {
        ALL, LINKED;

        static Policy parse(String value) {
            return switch (value) {
                case "all" -> ALL;
                case "linked" -> LINKED;
                default -> throw new IllegalArgumentException("Choose --evidence-policy all or linked");
            };
        }

        boolean includes(boolean linked) { return linked || this == ALL; }

        void warn(List<String> warnings, long unlinked) {
            if (this == LINKED) {
                warnings.add("WARNING. Linked-only sensitivity analysis. Excluded measurements from " + unlinked
                        + " nonempty evidence rows without MS/MS IDs. Peptide assignments and counts are unchanged. "
                        + "This does not reproduce a search with matching disabled.");
            } else if (unlinked > 0) {
                warnings.add("WARNING. Preserved " + unlinked + " matched evidence signals without MS/MS IDs.");
            }
        }
    }

    static final class Contribution {
        private int rows;
        private int nonempty;
        private final Signal signal = new Signal();

        void add(Signal value) throws IOException {
            rows++;
            if (!value.empty()) nonempty++;
            signal.add(value);
        }

        void add(Contribution source) throws IOException {
            rows = Math.addExact(rows, source.rows);
            nonempty = Math.addExact(nonempty, source.nonempty);
            signal.add(source.signal);
        }

        void write(Writer w, String key, boolean linked, Policy policy) throws IOException {
            w.write(key + "\t" + linked + "\t" + policy.includes(linked) + "\t" + rows + "\t" + nonempty);
            signal.write(w);
        }
    }

    static void header(Writer w, String key) throws IOException {
        w.write(key + "\thas_msms_ids\tincluded\tevidence_rows\tnonempty_rows\t" + String.join("\t", NAMES) + "\n");
    }

    /** One instance per peptide or protein group. Raw, corrected and count totals stay separate. */
    static final class Parts {
        private final Contribution linked = new Contribution();
        private final Contribution unlinked = new Contribution();

        void add(boolean hasIds, Signal signal) throws IOException {
            (hasIds ? linked : unlinked).add(signal);
        }

        void add(Parts source) throws IOException {
            linked.add(source.linked);
            unlinked.add(source.unlinked);
        }

        void write(Writer w, int group, Policy policy, Map<String,Long> totals) throws IOException {
            linked.write(w, Integer.toString(group), true, policy);
            unlinked.write(w, Integer.toString(group), false, policy);
            if (unlinked.nonempty > 0) {
                totals.merge("groups_with_unlinked_signal", 1L, Long::sum);
                if (linked.nonempty == 0) totals.merge("groups_with_only_unlinked_signal", 1L, Long::sum);
            }
        }
    }

    private record Key(String type, boolean linked) {}

    static final class Types {
        private final Map<Key,Contribution> byType = new LinkedHashMap<>();

        void add(String type, boolean linked, Signal value) throws IOException {
            byType.computeIfAbsent(new Key(type, linked), k -> new Contribution()).add(value);
        }

        void write(Path output, Policy policy) throws IOException {
            try (var w = Files.newBufferedWriter(output.resolve("evidence-types.tsv"))) {
                header(w, "type");
                for (var row : byType.entrySet()) {
                    var key = row.getKey();
                    row.getValue().write(w, key.type(), key.linked(), policy);
                }
            }
        }
    }
}
