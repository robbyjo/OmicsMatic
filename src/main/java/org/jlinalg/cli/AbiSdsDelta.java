/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.*;

/** Plate-specific RQ detector statistics from the validated, uncollapsed SDS well table. */
final class AbiSdsDelta {
    private AbiSdsDelta() {}

    private record Sample(String plate, String id) {}
    private record Group(Sample sample, String detector, String task) {}
    private static final class Stats {
        int n, omitted, undetermined, flaggedUsed;
        double mean, ss;

        void add(String[] fields) throws IOException {
            if ("TRUE".equals(fields[8])) { omitted++; return; }
            if ("Undetermined".equals(fields[7])) { undetermined++; return; }
            if ("Flagged".equals(fields[3])) flaggedUsed++;
            double ct = Double.parseDouble(fields[7]);
            double d = ct - mean;
            mean += d / ++n;
            ss += d * (ct - mean);
            if (!Double.isFinite(ss) || !Double.isFinite(mean)) throw new IOException("Ct statistics overflow.");
        }

        double varianceOfMean() { return ss / (n - 1) / n; }
    }

    static void summarize(Path wells, Path output, List<String> warnings) throws IOException {
        Map<Group, Stats> groups = new LinkedHashMap<>();
        try (var r = Files.newBufferedReader(wells)) {
            if (!"row_id\tplate\tposition\tflag\tsample_id\tdetector\ttask\tct\tomit\tqc_flags".equals(r.readLine()))
                throw new IOException("Invalid SDS well header.");
            String line;
            while ((line = r.readLine()) != null) {
                String[] f = line.split("\t", -1);
                if (f.length != 10) throw new IOException("Invalid SDS well row.");
                Group g = new Group(new Sample(f[1], f[4]), f[5], f[6]);
                groups.computeIfAbsent(g, k -> new Stats()).add(f);
            }
        }
        Map<Sample, List<Group>> refs = new HashMap<>();
        groups.forEach((g, s) -> {
            if ("Endogenous Control".equals(g.task) && s.n > 0)
                refs.computeIfAbsent(g.sample, k -> new ArrayList<>()).add(g);
        });
        int flagged = 0, missingControl = 0, missingTarget = 0, missingSe = 0, other = 0;
        try (var w = Files.newBufferedWriter(output, StandardOpenOption.CREATE_NEW)) {
            w.write("plate\tsample_id\tdetector\ttask\tn\tomitted\tundetermined\tflagged_used\tmean_ct"
                    + "\tcontrol\tdelta_ct\tse\tstatus\n");
            for (var entry : groups.entrySet()) {
                Group g = entry.getKey();
                Stats t = entry.getValue();
                flagged += t.flaggedUsed;
                List<Group> candidates = refs.getOrDefault(g.sample, List.of());
                String delta = "NA", se = "NA", control = "NA", status;
                if ("Endogenous Control".equals(g.task)) {
                    status = t.n == 0 ? "EMPTY_CONTROL" : "CONTROL";
                } else if (!"Target".equals(g.task)) {
                    status = "OTHER_TASK";
                    other++;
                } else if (candidates.size() != 1) {
                    status = candidates.isEmpty() ? "NO_CONTROL" : "MULTIPLE_CONTROLS";
                    missingControl++;
                } else {
                    Group ref = candidates.get(0);
                    control = ref.detector;
                    Stats c = groups.get(ref);
                    if (t.n == 0) {
                        status = "NO_CT";
                        missingTarget++;
                    } else {
                        delta = Double.toString(t.mean - c.mean);
                        if (t.n > 1 && c.n > 1) {
                            se = Double.toString(Math.sqrt(t.varianceOfMean() + c.varianceOfMean()));
                            status = "OK";
                        } else {
                            status = "NO_SE";
                            missingSe++;
                        }
                    }
                }
                w.write(g.sample.plate + "\t" + g.sample.id + "\t" + g.detector + "\t" + g.task + "\t" + t.n
                        + "\t" + t.omitted + "\t" + t.undetermined + "\t" + t.flaggedUsed + "\t"
                        + (t.n == 0 ? "NA" : Double.toString(t.mean)) + "\t" + control + "\t" + delta + "\t" + se
                        + "\t" + status + "\n");
            }
        }
        if (flagged > 0) warnings.add("QC REVIEW. Detector statistics include " + flagged
                + " flagged numeric wells without Omit. Review these wells before interpreting delta-ct.tsv.");
        if (missingControl > 0) warnings.add("CONTROL. " + missingControl
                + " targets lack a unique measured control. Check plate, sample and endogenous detector assignments.");
        if (missingTarget > 0) warnings.add("NO CT. " + missingTarget
                + " targets lack usable Ct. Leave delta Ct missing, even if the export used a cycle limit.");
        if (missingSe > 0) warnings.add("NO SE. " + missingSe
                + " comparisons have fewer than two observations on at least one side. See n in delta-ct.tsv.");
        if (other > 0) warnings.add("OTHER TASK. " + other + " detector groups have means only. Review task labels.");
    }
}
