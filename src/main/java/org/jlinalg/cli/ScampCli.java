/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Native numerical counterpart to SCAMP 2024 v4 sleepcalc3 for minute-resolution activity. */
final class ScampCli {
    private ScampCli() {}

    private static final int DAY = 1440;
    private static final int HALF = 720;
    private static final int THRESHOLD = 5;
    private static final String[] PHASES = {"light", "dark", "full"};
    private static final String METRICS = "stdur sfreq smax smeandur smedian oamean atcounts namean "
            + "ameandur afreq atdur latency MeanWakeningsDur wmax WSdiff Pdoze Pwake";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    scamp sleep --activity counts.tsv [--days 4] --out NEW
                    SCAMP 2024 v4 sleep measures for prepared Drosophila activity records.
                    Group TSV rows by fly. Supply fly, minute (1-based from lights on), activity (nonnegative integer).
                    Use complete consecutive 24-hour days with a 12-hour light and 12-hour dark phase.
                    Reports half-hour values, 12/24-hour metrics and per-fly averages. Runs of five or
                    more consecutive inactive minutes count as sleep, including the first four minutes.
                    SKIP3 missing input. FAIL2 invalid data. Inspect WARNINGS.md and docs/literature/scamp.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("sleep")) throw new IllegalArgumentException("Select sleep");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("activity", "days", "out"));
            return VariantScoreAnalysis.execute("scamp", "sleep", opts, out, err, (dir, info, warnings) -> {
                int days = positive(opts.getOrDefault("days", "4"), "days");
                if (days > 366) throw new IOException("Provide at most 366 consecutive days per fly");
                Pin source = input(opts, "activity");
                int[] counts = new int[DAY * days];
                Set<String> flies = new HashSet<>();
                String fly = null;
                int size = 0;
                int silent = 0;
                long undefined = 0;
                try (var r = open(source.path(), "fly", "minute", "activity");
                     var shortBins = output(dir, "half-hour.tsv", "fly", "day", "bin", "amean", "s30", "Pdoze30", "Pwake30");
                     var periods = output(dir, "periods.tsv", ("fly day phase " + METRICS).split(" "));
                     var means = output(dir, "averages.tsv", ("fly phase days " + METRICS).split(" "))) {
                    var tables = new Tables(shortBins, periods, means);
                    for (var row : r) {
                        String id = field(row, "fly");
                        if (!id.equals(fly)) {
                            if (fly != null) {
                                undefined += tables.record(fly, counts, size);
                                if (Arrays.stream(counts).allMatch(v -> v == 0)) silent++;
                            }
                            if (!flies.add(id)) throw new IOException("Keep all rows for fly " + id + " together");
                            fly = id;
                            size = 0;
                        }
                        int minute = positive(field(row, "minute"), "minute");
                        if (minute != size + 1 || size >= counts.length) {
                            throw new IOException("Check time order, gaps or duplicate minutes for fly " + fly
                                    + " at minute " + minute + ". Supply consecutive minutes 1 through " + counts.length);
                        }
                        try {
                            counts[size] = Integer.parseInt(field(row, "activity"));
                            if (counts[size] < 0) throw new NumberFormatException();
                        } catch (NumberFormatException ex) {
                            throw new IOException("Use nonnegative integer activity for fly " + fly + " at minute " + minute);
                        }
                        size++;
                    }
                    if (fly == null) throw new IOException("Supply at least one complete record");
                    undefined += tables.record(fly, counts, size);
                    if (Arrays.stream(counts).allMatch(v -> v == 0)) silent++;
                }
                source.check();
                if (silent > 0) warnings.add("Records with zero activity throughout the measurement period = " + silent + ". Confirm monitor quality "
                        + "and exclusions before interpreting sleep. These records were retained.");
                if (undefined > 0) warnings.add(undefined + " individual bin metrics have an empty denominator. "
                        + "Review NaN values in half-hour.tsv and periods.tsv. The averages omit undefined values.");
                info.put("reference", "SCAMP 2024_v4 sleepcalc3");
                info.put("days", days);
                info.put("flies", flies.size());
                info.put("sleep_threshold_minutes", THRESHOLD);
                info.put("activity_sha256", source.sha256());
                info.put("all_zero_records", silent);
                info.put("undefined_bin_metrics", undefined);
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See scamp --help.");
            return 2;
        }
    }

    private record Tables(VariantScoreAnalysis.TableWriter halfHour, VariantScoreAnalysis.TableWriter periods,
                          VariantScoreAnalysis.TableWriter averages) {
        long record(String fly, int[] activity, int length) throws IOException {
            if (length != activity.length) throw new IOException("Incomplete record for fly " + fly + ". Expected "
                    + activity.length + " minutes, found " + length + ". Check --days and missing data");
            boolean[] asleep = new boolean[length];
            // Threshold the uninterrupted series first, even across light changes and day boundaries.
            for (int i = 0; i < length;) {
                if (activity[i] != 0) {
                    i++;
                    continue;
                }
                int start = i;
                while (i < length && activity[i] == 0) i++;
                if (i - start >= THRESHOLD) Arrays.fill(asleep, start, i, true);
            }
            int[] starts = new int[length];
            for (int i = 0; i < length;) {
                int first = i++;
                while (i < length && asleep[i] == asleep[first]) i++;
                starts[first] = i - first;
            }
            int days = length / DAY;
            int metrics = METRICS.split(" ").length;
            double[][] totals = new double[3][metrics];
            int[][] defined = new int[3][metrics];
            long undefined = 0;
            for (int day = 0; day < days; day++) {
                for (int bin = 0; bin < 48; bin++) {
                    var half = new Bin(activity, asleep, day * DAY + bin * 30, 30);
                    halfHour.printRecord(fly, day + 1, bin + 1, half.count, half.sleep, half.doze(), half.wake());
                    if (Double.isNaN(half.doze())) undefined++;
                    if (Double.isNaN(half.wake())) undefined++;
                }
                for (int phase = 0; phase < 3; phase++) {
                    int start = day * DAY + (phase == 1 ? HALF : 0);
                    var bin = new Bin(activity, asleep, start, phase == 2 ? DAY : HALF);
                    double[] row = bin.metrics(asleep, starts);
                    print(periods, fly, day + 1, PHASES[phase], row);
                    for (int j = 0; j < metrics; j++) {
                        if (Double.isNaN(row[j])) undefined++;
                        else {
                            defined[phase][j]++;
                            totals[phase][j] += row[j];
                        }
                    }
                }
            }
            for (int phase = 0; phase < 3; phase++) {
                for (int j = 0; j < metrics; j++) totals[phase][j] /= defined[phase][j];
                print(averages, fly, PHASES[phase], days, totals[phase]);
            }
            return undefined;
        }

        private static void print(VariantScoreAnalysis.TableWriter table, String fly, Object second,
                                  Object third, double[] row) throws IOException {
            Object[] values = new Object[row.length + 3];
            values[0] = fly;
            values[1] = second;
            values[2] = third;
            for (int i = 0; i < row.length; i++) values[i + 3] = row[i];
            table.printRecord(values);
        }
    }

    private static final class Bin {
        final int from, width;
        long count;
        int active, sleep, latency, activeOrigins, toInactive, toActive;

        Bin(int[] activity, boolean[] asleep, int from, int width) {
            this.from = from;
            this.width = width;
            latency = width;
            for (int i = from; i < from + width; i++) {
                count += activity[i];
                if (activity[i] != 0) active++;
                if (asleep[i]) {
                    if (sleep == 0) latency = i - from + 1;
                    sleep++;
                }
                // Transition probabilities use raw activity and exclude pairs spanning two bins.
                if (i == from) continue;
                if (activity[i - 1] != 0) {
                    activeOrigins++;
                    if (activity[i] == 0) toInactive++;
                } else if (activity[i] != 0) toActive++;
            }
        }

        double doze() { return (double) toInactive / activeOrigins; }
        double wake() { return (double) toActive / (width - 1 - activeOrigins); }

        double[] metrics(boolean[] asleep, int[] starts) {
            // Episode counts and lengths belong entirely to the bin containing their first minute.
            int[] bouts = new int[width];
            int n = 0, m = 0, wakeMax = 0, totalWake = 0, totalSleep = 0;
            for (int i = from; i < from + width; i++) {
                int duration = starts[i];
                if (duration == 0) continue;
                if (asleep[i]) {
                    bouts[n++] = duration;
                    totalSleep += duration;
                } else {
                    m++;
                    totalWake += duration;
                    wakeMax = Math.max(wakeMax, duration);
                }
            }
            Arrays.sort(bouts, 0, n);
            int sleepMax = n == 0 ? 0 : bouts[n - 1];
            double median = n == 0 ? 0 : (bouts[n / 2] + bouts[(n - 1) / 2]) / 2.0;
            int awake = width - sleep;
            return new double[]{sleep, n, sleepMax, n == 0 ? 0 : (double) totalSleep / n, median,
                    awake == 0 ? 0 : (double) count / awake, count, (double) count / active,
                    m == 0 ? 0 : (double) totalWake / m, m, awake, latency,
                    m == 0 ? 0 : (double) (awake - latency + 1) / m, wakeMax, wakeMax - sleepMax, doze(), wake()};
        }
    }
}
