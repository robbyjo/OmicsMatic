/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

/** Verifies original round structure and publishes all raw RS rows with their round parameters. */
final class PsmcReport {
    private PsmcReport() { }

    private static double finite(String text) throws IOException {
        try {
            double number = Double.parseDouble(text);
            if (Double.isFinite(number)) return number;
        } catch (NumberFormatException ignored) {
            // The original C runtime also spells nonfinite values in lower case.
        }
        throw new IOException("Nonfinite or invalid fitted PSMC number: "+text);
    }

    static void check(Path file, Path output, int iterations, int intervals, long[] counts,
                      Map<String,Object> manifest,List<String> warnings) throws IOException {
        boolean version = false, observations = false, open = false, parameters = false;
        int round = -1, next = 0, nonfiniteRi = 0;
        long rows = 0;
        String theta = null, rho = null, likelihood = null;
        try (var in = Files.newBufferedReader(file); var table = Files.newBufferedWriter(output)) {
            table.write("iteration\tinterval\tstart_2N0\tlambda\texpected_recombinations\tprior_probability\tposterior_probability\ttheta0\trho0\tlog_likelihood\n");
            for (String line; (line=in.readLine())!=null;) {
                String[] f = line.split("\t",-1);
                switch (f[0]) {
                    case "MM" -> {
                        if (line.equals("MM\tVersion: "+PsmcCli.VERSION)) version = true;
                        if (line.equals("MM\tn_seqs:"+counts[0]+", sum_L:"+(counts[1]+counts[2])+", sum_n:"+counts[2])) observations = true;
                    }
                    case "RD" -> {
                        if (open || f.length != 2 || !f[1].equals(String.valueOf(++round))) throw new IOException("Out-of-order PSMC round");
                        open = true; next = 0; parameters = false; theta = null; rho = null; likelihood = null;
                    }
                    case "LK" -> {
                        if (!open || f.length != 2 || likelihood != null) throw new IOException("Invalid likelihood record");
                        finite(f[1]); likelihood = f[1];
                    }
                    case "TR" -> {
                        if (!open || f.length != 3 || theta != null || finite(f[1]) <= 0 || finite(f[2]) <= 0)
                            throw new IOException("Invalid fitted theta or rho");
                        theta = f[1]; rho = f[2];
                    }
                    case "RI" -> {
                        if (f.length != 2 || !open) throw new IOException("Invalid relative-information record");
                        if (f[1].toLowerCase(java.util.Locale.ROOT).matches("[-+]?(inf(inity)?|nan)")) nonfiniteRi++;
                        else finite(f[1]);
                    }
                    case "RS" -> {
                        if (f.length != 7 || !open || theta == null || likelihood == null || !f[1].equals(String.valueOf(next++)))
                            throw new IOException("Invalid PSMC interval order or missing fitted parameters");
                        for (int i=2; i<f.length; i++) finite(f[i]);
                        if (Double.parseDouble(f[2]) < 0 || Double.parseDouble(f[3]) <= 0)
                            throw new IOException("PSMC returned an invalid time or population size");
                        table.write(round+"\t"+line.substring(3)+"\t"+theta+"\t"+rho+"\t"+likelihood+"\n");
                        rows++;
                    }
                    case "PA" -> {
                        if (!open || f.length != 2 || parameters) throw new IOException("Unexpected PSMC parameter record");
                        String[] values = f[1].split(" ");
                        if (values.length < 4 || PsmcCli.intervals(values[0]) != intervals) throw new IOException("Inconsistent PSMC model pattern");
                        for (int i=1; i<values.length; i++) finite(values[i]);
                        parameters = true;
                    }
                    case "//" -> {
                        if (!open || !parameters || next != intervals) throw new IOException("Incomplete PSMC interval block");
                        open = false;
                    }
                    default -> { /* Auxiliary fields remain intact in the original result. */ }
                }
            }
        }
        if (!version || !observations || open || round != iterations)
            throw new IOException("PSMC output is incomplete or its edition or observation counts differ");
        manifest.put("rounds_including_initialization",round+1);
        manifest.put("intervals_per_round",intervals);
        manifest.put("interval_rows",rows);
        manifest.put("nonfinite_relative_information_records",nonfiniteRi);
        if (nonfiniteRi>0) warnings.add("The original reported "+nonfiniteRi+" nonfinite RI (relative information) diagnostics. See result.psmc for the affected rounds.");
    }
}
