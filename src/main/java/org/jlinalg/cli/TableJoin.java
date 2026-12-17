/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.AbstractList;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;

/** Equality joins on exact text fields, with dplyr ordering for local data frames. */
final class TableJoin {
    private TableJoin() {}

    private static final Set<String> TYPES = Set.of("inner", "left", "right", "full", "semi", "anti");
    private static final Set<String> RELATIONSHIPS = Set.of(
            "warn", "one-to-one", "one-to-many", "many-to-one", "many-to-many");

    private static final class Matches {
        final List<Integer> rightRows = new ArrayList<>();
        int leftCount;
    }

    static void run(TableFrame left, TableFrame right, Path dir, Map<String,String> opts,
                    Map<String,Object> meta, List<String> warnings) throws IOException {
        if (!opts.containsKey("by")) throw new IOException("Specify --by with the left key columns");
        List<String> by = TableFrame.columns(opts.get("by"));
        if (by.isEmpty()) throw new IOException("Supply at least one column for --by");
        List<String> rightBy = opts.containsKey("right-by") ? TableFrame.columns(opts.get("right-by")) : by;
        if (by.size() != rightBy.size())
            throw new IOException("Provide the same number of columns in --by and --right-by, in matching order");
        String type = opts.getOrDefault("type", "left");
        String na = opts.getOrDefault("na-matches", "na");
        String relationship = opts.getOrDefault("relationship", "warn");
        if (!TYPES.contains(type)) throw new IOException("Choose inner, left, right, full, semi or anti for --type");
        if (!na.equals("na") && !na.equals("never")) throw new IOException("Choose na or never for --na-matches");
        if (!RELATIONSHIPS.contains(relationship))
            throw new IOException("Choose warn, one-to-one, one-to-many, many-to-one or many-to-many for --relationship");

        boolean filter = type.equals("semi") || type.equals("anti");
        boolean never = na.equals("never");
        int[] x = new int[by.size()];
        int[] y = new int[by.size()];
        for (int i = 0; i < by.size(); i++) {
            x[i] = left.index(by.get(i));
            y[i] = right.index(rightBy.get(i));
        }
        JoinedRows result = new JoinedRows(left, right, rightBy, x, y, filter);
        Map<List<String>,Matches> lookup = new HashMap<>();
        for (int j = 0; j < right.rows().size(); j++) {
            List<String> key = key(right.rows().get(j), y, never);
            if (key != null) lookup.computeIfAbsent(key, k -> new Matches()).rightRows.add(j);
        }

        BitSet matchedRight = new BitSet(right.rows().size());
        int matchedLeft = 0;
        long pairs = 0;
        int repeatedX = 0, repeatedY = 0;
        for (int i = 0; i < left.rows().size(); i++) {
            List<String> row = left.rows().get(i);
            List<String> key = key(row, x, never);
            Matches matches = key == null ? null : lookup.get(key);
            if (matches != null) {
                matchedLeft++;
                pairs += matches.rightRows.size();
                if (++matches.leftCount == 1) {
                    for (int j : matches.rightRows) matchedRight.set(j);
                } else if (repeatedY == 0) {
                    repeatedY = matches.rightRows.get(0) + 1;
                }
                if (matches.rightRows.size() > 1 && repeatedX == 0) repeatedX = i + 1;
            }
            if (filter) {
                if ((matches != null) == type.equals("semi")) result.append(row, null);
            } else if (matches != null) {
                result.append(row, matches.rightRows);
            } else if (type.equals("left") || type.equals("full")) {
                result.append(row, null);
            }
        }
        if (repeatedX != 0 && (relationship.equals("one-to-one") || relationship.equals("many-to-one")))
            throw new IOException("Left row " + repeatedX + " matches multiple right rows. Check --by and --relationship");
        if (repeatedY != 0 && (relationship.equals("one-to-one") || relationship.equals("one-to-many")))
            throw new IOException("Right row " + repeatedY + " matches multiple left rows. Check --by and --relationship");
        if (repeatedX != 0 && repeatedY != 0 && relationship.equals("warn") && !filter)
            warnings.add("Unexpected many-to-many join. Left row " + repeatedX + " and right row " + repeatedY
                    + " each have multiple matches. Check --by or set --relationship many-to-many if intended.");
        if (type.equals("right") || type.equals("full")) {
            List<Integer> remaining = new ArrayList<>();
            for (int j = matchedRight.nextClearBit(0); j < right.rows().size(); j = matchedRight.nextClearBit(j + 1))
                remaining.add(j);
            if (!remaining.isEmpty()) result.append(null, remaining);
        }

        meta.put("type", type);
        meta.put("by", by);
        meta.put("right_by", rightBy);
        meta.put("na_matches", na);
        meta.put("relationship", relationship);
        meta.put("matched_left_rows", matchedLeft);
        meta.put("matched_right_rows", matchedRight.cardinality());
        meta.put("matched_pairs", pairs);
        meta.put("output_rows", result.size());
        TableFrame.write(dir, result.names, result);
    }

    // A tuple avoids collisions when a key field contains a delimiter.
    private static List<String> key(List<String> row, int[] columns, boolean never) {
        List<String> tuple = new ArrayList<>(columns.length);
        for (int column : columns) {
            String value = row.get(column);
            if (never && TableFrame.missing(value)) return null;
            tuple.add(value);
        }
        return tuple;
    }

    // Reuse each right-side index list across matching rows. Only materialize a
    // joined row when the writer asks for it, including for many-to-many joins.
    private record Block(int first, List<String> left, List<Integer> matches) {}

    private static final class JoinedRows extends AbstractList<List<String>> {
        private final List<Block> blocks = new ArrayList<>();
        private final List<String> names = new ArrayList<>();
        private final List<Integer> extra = new ArrayList<>();
        private final TableFrame right;
        private final int[] coalesce;
        private final boolean filter;
        private int size;

        JoinedRows(TableFrame left, TableFrame right, List<String> rightBy,
                   int[] x, int[] y, boolean filter) throws IOException {
            this.right = right;
            this.filter = filter;
            coalesce = new int[left.names().size()];
            Arrays.fill(coalesce, -1);
            for (int k = 0; k < x.length; k++) coalesce[x[k]] = y[k];
            if (filter) {
                names.addAll(left.names());
                return;
            }
            // Only right payload columns participate in suffixing. A left key
            // retains its name even when the right table has that name as payload.
            var keys = new HashSet<>(rightBy);
            var shared = new HashSet<>(left.names());
            shared.retainAll(new HashSet<>(right.names()));
            shared.removeAll(keys);
            for (int i = 0; i < left.names().size(); i++) {
                String name = left.names().get(i);
                names.add(coalesce[i] < 0 && shared.contains(name) ? name + ".x" : name);
            }
            for (int i = 0; i < right.names().size(); i++) {
                String name = right.names().get(i);
                if (!keys.contains(name)) {
                    names.add(shared.contains(name) ? name + ".y" : name);
                    extra.add(i);
                }
            }
            if (new HashSet<>(names).size() != names.size())
                throw new IOException("Rename columns to avoid a duplicate output name after adding .x and .y");
        }

        void append(List<String> row, List<Integer> matches) throws IOException {
            int count = matches == null ? 1 : matches.size();
            if (Integer.MAX_VALUE - size < count)
                throw new IOException("Join exceeds the row limit. Check --by and repeated keys");
            blocks.add(new Block(size, row, matches));
            size += count;
        }

        @Override public int size() { return size; }

        @Override public List<String> get(int index) {
            Objects.checkIndex(index, size);
            int lo = 0, hi = blocks.size();
            while (lo + 1 < hi) {
                int mid = (lo + hi) >>> 1;
                if (blocks.get(mid).first() <= index) lo = mid;
                else hi = mid;
            }
            Block block = blocks.get(lo);
            if (filter) return block.left();
            List<String> row = block.matches() == null ? null
                    : right.rows().get(block.matches().get(index - block.first()));
            List<String> output = new ArrayList<>(names.size());
            if (block.left() != null) output.addAll(block.left());
            else for (int column : coalesce) output.add(column < 0 ? "NA" : row.get(column));
            for (int column : extra) output.add(row == null ? "NA" : row.get(column));
            return output;
        }
    }
}
