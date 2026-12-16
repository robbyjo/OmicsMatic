/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.regex.Pattern;

/** Reads one PSMC run. The two source exporters use different records and precision. */
final class PsmcFit {
    record State(double time, double size, double recombinations, double sigma, double posteriorSigma) {}
    record Parameters(String pattern, String theta, String rho, double maximumTime, int[] widths, double[] sizes) {
        int states() {
            int n = 0;
            for (int width : widths) n += width;
            return n;
        }
    }

    static final class Round {
        final int index;
        final int skip;
        double ri = Double.NaN;
        double theta = Double.NaN;
        double rho = Double.NaN;
        double dt;
        Parameters parameters;
        final List<State> states = new ArrayList<>();
        Round(int index, int skip) { this.index = index; this.skip = skip; }
    }

    private static final Pattern SKIP = Pattern.compile("\\bskip:(\\d+)");
    private static final Pattern GROUP = Pattern.compile("(?:(\\d+)\\*)?(\\d+)");
    private static final int STATE_CAP = 1_000_000;
    private PsmcFit() {}

    static double number(String text, String field, boolean positive) throws IOException {
        double value;
        try { value = Double.parseDouble(text); }
        catch (NumberFormatException ex) { throw new IOException("Invalid " + field + " value " + text); }
        if (!Double.isFinite(value) || (positive ? value <= 0 : value < 0))
            throw new IOException("Invalid " + field + " value " + text);
        return value;
    }

    static Round read(Path file, int iteration, int minimum, boolean trajectory) throws IOException {
        Round active = null, chosen = null;
        int skip = 1, previous = -1;
        try (var reader = FollowupSupport.textReader(file)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = line.strip().split("\\s+");
                if (Character.isDigit(f[0].charAt(0)) && previous < 0 && !trajectory) {
                    Round standalone = new Round(-1, 1);
                    standalone.parameters = parameters(f, 0);
                    while ((line = reader.readLine()) != null)
                        if (!line.isBlank()) throw new IOException("Expected a single parameter line");
                    return standalone;
                }
                if (f[0].equals("MM")) {
                    var match = SKIP.matcher(line);
                    if (match.find()) {
                        skip = Integer.parseInt(match.group(1));
                        if (skip <= 0) throw new IOException("Invalid PSMC skip");
                    }
                } else if (f[0].equals("RD")) {
                    if (active != null) throw new IOException("Unterminated selected round " + active.index);
                    require(f, 2);
                    int index = Integer.parseInt(f[1]);
                    if (index <= previous) throw new IOException("Supply one run per file with increasing RD numbers");
                    previous = index;
                    if (index == iteration || (iteration < 0 && index >= minimum)) active = new Round(index, skip);
                } else if (active != null) {
                    switch (f[0]) {
                        case "RI" -> {
                            require(f, 2);
                            if (!f[1].toLowerCase(java.util.Locale.ROOT).matches("[+-]?(nan|inf(inity)?)"))
                                active.ri = Double.parseDouble(f[1]);
                        }
                        case "TR" -> {
                            require(f, 3);
                            active.theta = number(f[1], "TR theta", true);
                            active.rho = number(f[2], "TR rho", false);
                        }
                        case "DT" -> { require(f, 2); active.dt = number(f[1], "divergence offset", false); }
                        case "PA" -> {
                            if (active.parameters != null) throw new IOException("Duplicate PA in round " + active.index);
                            active.parameters = parameters(f, 1);
                        }
                        case "RS" -> {
                            if (trajectory) {
                                require(f, 7);
                                int k = Integer.parseInt(f[1]);
                                if (k != active.states.size() || k >= STATE_CAP) throw new IOException("Invalid RS state index " + k);
                                double time = number(f[2], "RS time", false);
                                if (k > 0 && time <= active.states.get(k - 1).time()) throw new IOException("Non-increasing RS times");
                                active.states.add(new State(time, number(f[3], "RS size", false),
                                        number(f[4], "RS recombinations", false), number(f[5], "RS sigma", false),
                                        number(f[6], "RS posterior sigma", false)));
                            }
                        }
                        case "//" -> {
                            if (iteration >= 0 || (Double.isFinite(active.ri) && (chosen == null || active.ri < chosen.ri)))
                                chosen = active;
                            active = null;
                        }
                        default -> { /* Comments and other inference diagnostics do not supply fitted intervals. */ }
                    }
                }
            }
        }
        if (active != null) throw new IOException("Unterminated selected round " + active.index);
        if (chosen == null || chosen.parameters == null) throw new IOException("No complete requested RD/PA round");
        if (trajectory && (!Double.isFinite(chosen.ri) || !Double.isFinite(chosen.theta) || !Double.isFinite(chosen.rho)
                || chosen.states.size() != chosen.parameters.states()))
            throw new IOException("Selected plotted round requires finite RI, TR and one RS per atomic state");
        return chosen;
    }

    private static void require(String[] fields, int n) throws IOException {
        if (fields.length != n) throw new IOException("Unexpected field count in " + fields[0]);
    }

    private static Parameters parameters(String[] fields, int offset) throws IOException {
        if (fields.length < offset + 5) throw new IOException("Incomplete PSMC parameter line");
        String pattern = fields[offset];
        List<Integer> groups = new ArrayList<>();
        long states = 0;
        for (String token : pattern.split("\\+", -1)) {
            var m = GROUP.matcher(token);
            if (!m.matches()) throw new IOException("Invalid PSMC interval pattern " + pattern);
            int repeat = m.group(1) == null ? 1 : Integer.parseInt(m.group(1));
            int width = Integer.parseInt(m.group(2));
            states += (long) repeat * width;
            if (repeat < 1 || width < 1 || states > STATE_CAP) throw new IOException("Invalid PSMC interval count");
            for (int i = 0; i < repeat; i++) groups.add(width);
        }
        if (states < 2 || fields.length < offset + 4 + groups.size()) throw new IOException("Missing PA states or size parameters");
        number(fields[offset + 1], "PA theta", true);
        number(fields[offset + 2], "PA rho", false);
        double mt = Double.parseDouble(fields[offset + 3]);
        if (!Double.isFinite(mt)) throw new IOException("Non-finite PA maximum time");
        double[] sizes = new double[groups.size()];
        for (int i = 0; i < sizes.length; i++) sizes[i] = number(fields[offset + 4 + i], "PA size", false);
        return new Parameters(pattern, fields[offset + 1], fields[offset + 2], mt,
                groups.stream().mapToInt(Integer::intValue).toArray(), sizes);
    }
}
