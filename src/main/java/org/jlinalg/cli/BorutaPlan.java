/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.InputStreamReader;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.SplittableRandom;
import java.util.stream.IntStream;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVFormat;

/** Balanced feature-selection cohorts, in iteration order and sorted by zero-based input position. */
final class BorutaPlan {
    private BorutaPlan() {}

    private static final int MAX_ITERATIONS = 100;
    private static final int MAX_INDICES = 10_000_000;
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
            .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();

    /** Select the positive subset once. Draw controls afresh without replacement within each iteration. */
    static List<int[]> sample(int[] y, int repeats, long seed, boolean preselected) throws IOException {
        if (repeats < 1 || repeats > MAX_ITERATIONS)
            throw new IOException("Choose between 1 and 100 Boruta selection iterations");
        int positives = countPositives(y);
        int n = preselected ? positives : positives / 2;
        if (n < 2)
            throw new IOException(preselected ? "Supply at least two preselected positives"
                    : "Supply at least four positives to reserve half for later analysis");
        if (y.length - positives < n)
            throw new IOException("Supply at least one distinct negative per selected positive");
        if (2L * repeats * n > MAX_INDICES)
            throw new IOException("Reduce iterations or cohort size to at most 10000000 selection row indices");

        int[] cases = new int[positives], controls = new int[y.length - positives];
        int a = 0, b = 0;
        for (int i = 0; i < y.length; i++) {
            if (y[i] == 1) cases[a++] = i;
            else controls[b++] = i;
        }
        var random = new SplittableRandom(seed);
        if (!preselected) draw(cases, n, random);
        var plan = new ArrayList<int[]>(repeats);
        for (int iteration = 0; iteration < repeats; iteration++) {
            draw(controls, n, random);
            int[] rows = new int[2 * n];
            System.arraycopy(cases, 0, rows, 0, n);
            System.arraycopy(controls, 0, rows, n, n);
            Arrays.sort(rows);
            plan.add(rows);
        }
        return List.copyOf(plan);
    }

    // A partial Fisher-Yates shuffle is uniform starting from any previous permutation.
    private static void draw(int[] pool, int count, SplittableRandom random) {
        for (int i = 0; i < count; i++) {
            int j = random.nextInt(i, pool.length);
            int saved = pool[i];
            pool[i] = pool[j];
            pool[j] = saved;
        }
    }

    private static int countPositives(int[] y) throws IOException {
        if (y == null) throw new IOException("Supply binary labels for Boruta selection");
        int count = 0;
        for (int v : y) {
            if (v != 0 && v != 1) throw new IOException("Use only 0 and 1 as selection class indices");
            count += v;
        }
        return count;
    }

    /** Explicit matched cohorts override the random split. Matching itself is the caller's responsibility. */
    static List<int[]> supplied(Path file, List<String> ids, int[] y) throws IOException {
        countPositives(y);
        if (ids == null || ids.size() != y.length)
            throw new IOException("Supply one training id per response");
        var index = new HashMap<String,Integer>();
        int pos = 0;
        for (String id : ids) {
            if (id == null || id.isBlank() || index.put(id, pos++) != null)
                throw new IOException("Use unique nonblank training ids for matched cohorts");
        }
        // Buffer primitive row positions so arbitrary input ordering needs no large boxed sets.
        var groups = new IntStream.Builder[MAX_ITERATIONS];
        int last = 0, count = 0;
        try (var raw = Files.newInputStream(file);
             var reader = new InputStreamReader(file.toString().endsWith(".gz") ? new GZIPInputStream(raw) : raw,
                     StandardCharsets.UTF_8.newDecoder());
             var table = TSV.parse(reader)) {
            if (!table.getHeaderNames().equals(List.of("iteration", "id")))
                throw new IOException("Use exactly iteration and id as the matched TSV header");
            for (var row : table) {
                if (!row.isConsistent())
                    throw new IOException("Expected two fields at matched data row " + row.getRecordNumber());
                if (++count > MAX_INDICES)
                    throw new IOException("Limit the membership table to 10000000 data rows");
                int iteration = iteration(row.get(0), row.getRecordNumber());
                Integer i = index.get(row.get(1));
                if (i == null) throw new IOException("Unknown training id at matched data row " + row.getRecordNumber());
                if (groups[iteration - 1] == null) groups[iteration - 1] = IntStream.builder();
                groups[iteration - 1].add(i);
                last = Math.max(last, iteration);
            }
        } catch (UncheckedIOException | IllegalArgumentException ex) {
            throw new IOException("Check encoding, header and quoting of the UTF-8 matched TSV", ex);
        }
        if (last == 0) throw new IOException("Supply at least one matched cohort");
        var plan = new ArrayList<int[]>(last);
        int[] first = null;
        for (int i = 0; i < last; i++) {
            if (groups[i] == null)
                throw new IOException("Use consecutive matched iterations starting at 1. Missing " + (i + 1));
            int[] rows = groups[i].build().toArray();
            groups[i] = null;
            Arrays.sort(rows);
            for (int j = 1; j < rows.length; j++)
                if (rows[j - 1] == rows[j])
                    throw new IOException("Repeated training id in matched iteration " + (i + 1));
            int[] cases = Arrays.stream(rows).filter(r -> y[r] == 1).toArray();
            if (cases.length < 2 || 2 * cases.length != rows.length)
                throw new IOException("Match equal counts of at least two positives and two negatives in iteration " + (i + 1));
            if (first == null) first = cases;
            else if (!Arrays.equals(first, cases))
                throw new IOException("Keep the same selected positives in every matched iteration");
            plan.add(rows);
        }
        return List.copyOf(plan);
    }

    private static int iteration(String value, long row) throws IOException {
        try {
            int n = Integer.parseInt(value);
            if (n >= 1 && n <= MAX_ITERATIONS && Integer.toString(n).equals(value)) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Use integer iteration numbers 1 through 100 at matched data row " + row);
    }
}
