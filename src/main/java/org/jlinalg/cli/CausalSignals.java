/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Replay LIANA+ 1.0.4's final objective in CORNETO's augmented edge order. */
final class CausalSignals {
    private CausalSignals() {}

    // Permit a small solver residual on each binary variable. Replay uses the unrounded values.
    private static final double RESIDUAL = 1e-5;

    static void verify(Path dir, double[] noise, double[] flow, int maxNodes, long maxEdges) throws IOException {
        try (var in = new DataInputStream(new BufferedInputStream(new GZIPInputStream(
                     Files.newInputStream(dir.resolve("signals.bin.gz")))));
             var fits = open(dir.resolve("fits.tsv"), "source","target","source_type","target_type","seed",
                     "edge_type","edge_pred_val","source_pred_val","target_pred_val");
             var report = Files.newBufferedWriter(dir.resolve("signal-checks.tsv"))) {
            var rows = fits.iterator();
            report.write("seed\tunmeasured_nodes\tmodel_edges\texported_signals\tflow_indicators\treplayed_noise\n");
            int nodes = in.readInt();
            if (nodes < 0 || nodes > maxNodes) throw new IOException("Invalid unmeasured node count");
            int size = -1;
            for (int seed = 0; seed < noise.length; seed++) {
                if (in.readInt() != seed) throw error(seed, "Out-of-order signal arrays");
                int edges = in.readInt();
                if (edges <= 0 || edges > maxEdges || (size != -1 && edges != size))
                    throw error(seed, "Inconsistent augmented graph size");
                size = edges;
                var rng = new AltAnalyzePcg64(seed);
                // Each unmeasured vertex consumes one uniform before the augmented edge vector.
                for (int i = 0; i < nodes; i++) rng.raw();
                double replay = 0, correction = 0;
                var pairs = new HashSet<List<String>>();
                for (int i = 0; i < edges; i++) {
                    double a = in.readDouble(), b = in.readDouble();
                    if (!binary(a) || !binary(b) || (a > 0.5 && b > 0.5))
                        throw error(seed, "Invalid activation or inhibition");
                    double coefficient = 0.01 + 0.01 * ((rng.raw() >>> 11) * 0x1.0p-53);
                    double term = coefficient * (a + b) - correction;
                    double next = replay + term;
                    correction = (next - replay) - term;
                    replay = next;
                    // CORNETO exports only selected signals. Include internal and boundary rows.
                    if (Math.abs(a - b) > 0.5) {
                        if (!rows.hasNext()) throw error(seed, "Missing fitted signal");
                        verifyRow(rows.next(), seed, a - b, pairs);
                    }
                }
                if (pairs.isEmpty()) throw error(seed, "No fitted signals");
                double tolerance = 1e-10 + 1e-12 * Math.abs(replay);
                if (!(noise[seed] > 0) || Math.abs(noise[seed] - replay) > tolerance)
                    throw error(seed, "Inconsistent edge perturbation");
                // Signal implies flow, but an active flow indicator need not transmit a signal.
                double residual = edges * RESIDUAL;
                if (flow[seed] < pairs.size() - residual || flow[seed] > edges + residual
                        || Math.abs(flow[seed] - Math.rint(flow[seed])) > residual)
                    throw error(seed, "Inconsistent flow indicator count");
                report.write(seed+"\t"+nodes+"\t"+edges+"\t"+pairs.size()+"\t"+flow[seed]+"\t"+replay+"\n");
            }
            if (rows.hasNext() || in.read() != -1) throw new IOException("Unexpected extra fitted signals");
        } catch (EOFException ex) {
            throw new IOException("Incomplete solver signal arrays. Check the runtime and available space", ex);
        }
    }

    private static boolean binary(double x) {
        return Math.abs(x) <= RESIDUAL || Math.abs(x - 1) <= RESIDUAL;
    }

    private static void verifyRow(CSVRecord row, int seed, double signal, Set<List<String>> pairs) throws IOException {
        if (!field(row,"seed").equals(Integer.toString(seed))
                || Math.abs(number(field(row,"edge_pred_val"),"edge_pred_val") - signal) > 1e-12)
            throw error(seed, "Fitted signal differs from solver output");
        String source = row.get("source"), target = row.get("target");
        if (source.equals(target) || !pairs.add(List.of(source,target)))
            throw error(seed, "Self-link or repeated directed pair");
        double sign = number(field(row,"edge_type"),"edge_type");
        double start = number(field(row,"source_pred_val"),"source_pred_val");
        double end = number(field(row,"target_pred_val"),"target_pred_val");
        if (!binary(Math.abs(start)) || !binary(Math.abs(end)))
            throw error(seed, "Invalid fitted node state");
        if (source.isBlank() || target.isBlank()) {
            if (sign != 0 || !((source.isEmpty() && target.equals("_s") && start == 0)
                    || (target.isEmpty() && source.equals("_t") && end == 0)))
                throw error(seed, "Unexpected flow boundary");
        } else if (Math.abs(sign) != 1 || Math.rint(start) * sign != Math.rint(signal)) {
            throw error(seed, "Fitted signal disagrees with signed source");
        }
    }

    private static IOException error(int seed, String detail) {
        return new IOException(detail + " at seed " + seed + ". Check the pinned LIANA+ and CORNETO solver configuration");
    }
}
