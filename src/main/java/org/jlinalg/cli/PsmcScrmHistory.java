/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

/** Describes a single, piecewise-constant population in a published scrm command. */
final class PsmcScrmHistory {
    record Event(double time, double size) {}
    private PsmcScrmHistory() {}

    static void write(Path input, Path work, double mu, double years, double age,
                      Map<String,Object> manifest) throws IOException {
        String text;
        try (var reader = FollowupSupport.textReader(input)) {
            text = reader.readLine();
            if (text == null) throw new IOException("Empty scrm history");
            String extra;
            while ((extra = reader.readLine()) != null) {
                if (!extra.isBlank()) throw new IOException("Supply one complete scrm command per file");
            }
        }
        String[] f = text.strip().split("\\s+");
        if (f.length < 3 || !f[0].equals("scrm") || !f[1].equals("2") || !f[2].equals("1"))
            throw new IOException("Expected a single-population 'scrm 2 1' demographic command");
        double theta = Double.NaN, rho = Double.NaN, length = Double.NaN, initial = 1;
        boolean initialSet = false;
        List<Event> events = new ArrayList<>();
        for (int i = 3; i < f.length;) {
            String option = f[i++];
            switch (option) {
                case "-t" -> {
                    if (i >= f.length || Double.isFinite(theta)) throw new IOException("Invalid or repeated -t");
                    theta = PsmcFit.number(f[i++], "regional theta", true);
                }
                case "-r" -> {
                    if (i + 1 >= f.length || Double.isFinite(rho)) throw new IOException("Invalid or repeated -r");
                    rho = PsmcFit.number(f[i++], "regional rho", false);
                    length = Long.parseLong(f[i++]);
                    if (length <= 0) throw new IOException("Region length must be positive");
                }
                case "-SC" -> {
                    if (i >= f.length || !f[i++].equals("abs")) throw new IOException("Expected -SC abs");
                }
                case "-p" -> {
                    if (i >= f.length || Integer.parseInt(f[i++]) < 1) throw new IOException("Invalid output precision");
                }
                case "-n" -> {
                    if (initialSet || i + 1 >= f.length || !f[i++].equals("1")) throw new IOException("Invalid -n population");
                    initial = PsmcFit.number(f[i++], "initial relative size", true);
                    initialSet = true;
                }
                case "-en" -> {
                    if (i + 2 >= f.length) throw new IOException("Incomplete -en event");
                    double time = PsmcFit.number(f[i++], "event time", false);
                    if (!f[i++].equals("1")) throw new IOException("Only population 1 is supported");
                    if (!events.isEmpty() && time <= events.get(events.size() - 1).time())
                        throw new IOException("Expected strictly increasing -en event times");
                    events.add(new Event(time, PsmcFit.number(f[i++], "relative population size", true)));
                }
                default -> throw new IOException("Unsupported scrm argument " + option + " in single-population history");
            }
        }
        if (!Double.isFinite(theta) || !Double.isFinite(length)) throw new IOException("Expected -t THETA and -r RHO LENGTH");
        if (events.isEmpty() || events.get(0).time() > 0) events.add(0, new Event(0, initial));
        double reference = PsmcTrajectory.referenceSize(theta / length, mu);
        try (var w = PsmcTrajectory.writer(work, "history.tsv")) {
            PsmcTrajectory.row(w, "interval", "left_4n0", "right_4n0", "relative_size", "left_generations",
                    "right_generations", "left_years", "right_years", "left_years_bp", "right_years_bp", "ne");
            for (int j = 0; j < events.size(); j++) {
                Event e = events.get(j);
                double right = j + 1 < events.size() ? events.get(j + 1).time() : Double.POSITIVE_INFINITY;
                double leftGenerations = 4 * reference * e.time();
                double rightGenerations = 4 * reference * right;
                PsmcTrajectory.row(w, j, e.time(), right, e.size(), leftGenerations, rightGenerations,
                        leftGenerations * years, rightGenerations * years, age + leftGenerations * years,
                        age + rightGenerations * years, reference * e.size());
            }
        }
        manifest.put("regional_theta", theta);
        manifest.put("regional_rho", rho);
        manifest.put("region_length_bp", (long) length);
        manifest.put("reference_diploid_population_size", reference);
        manifest.put("sample_age_years_before_present", age);
        manifest.put("intervals", events.size());
    }
}
