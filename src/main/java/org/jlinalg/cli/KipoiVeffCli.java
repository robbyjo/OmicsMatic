/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P154 scalar score transforms and fixed, supplied principal axes. */
final class KipoiVeffCli {
    private KipoiVeffCli() {}
    private static final int CHANNELS = 919, PCS = 6;
    private static final String HELP = """
            kipoi-veff2 score --input pairs.tsv[.gz] --out NEW
              Anonymous id, channel (1..919), ref and alt. Supply existing numeric
              predictions. P154 uses diff. Other upstream transforms are also reported.
            kipoi-veff2 project --input scores.tsv[.gz] --basis axes.tsv[.gz] --out NEW
              Supply id, channel, diff in blocks of 919 channels numbered in order.
              Axes need channel, mean, sd, pc1 to pc6 in the same order.
            No raw inputs, individual identifiers or model inference. Read WARNINGS.md
            and analysis-status.json. SKIP3 missing file. FAIL2 invalid table or request.
            See docs/literature/kipoi-veff2.md for scope and boundary behavior.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            require(op.equals("score") || op.equals("project"), "Choose score or project");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    op.equals("score") ? Set.of("input","out") : Set.of("input","out","basis"));
            return VariantScoreAnalysis.execute("kipoi-veff2",op,options,out,err,(dir,m,warnings) -> {
                var data = input(options,"input");
                m.put("study","P154");
                m.put("input_sha256",data.sha256());
                m.put("kipoi_veff2","63e42a48b6fd9d8243b9a32aaf187f920cba0c02");
                m.put("deeprvat","c60c2c74c8ba0370de96c98dfa85f43fc04f5521");
                if (op.equals("score")) {
                    score(data.path(),dir,warnings);
                } else {
                    var basis = input(options,"basis");
                    m.put("basis_sha256",basis.sha256());
                    project(data.path(),basis.path(),dir,warnings);
                    basis.check();
                }
                data.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See kipoi-veff2 --help.");
            return 2;
        }
    }

    private static void require(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private static String key(CSVRecord row) throws IOException {
        String id = field(row,"id");
        require(id.matches("[A-Za-z0-9_][A-Za-z0-9_.-]{0,79}") && !id.equals("NA"),
                "Use anonymous keys at row " + row.getRecordNumber());
        return id;
    }

    private static int channel(CSVRecord row) throws IOException {
        String raw = field(row,"channel");
        require(raw.matches("[1-9][0-9]{0,2}") && Integer.parseInt(raw) <= CHANNELS,
                "Expected a channel from 1 to 919 at row " + row.getRecordNumber());
        return Integer.parseInt(raw);
    }

    private static double value(CSVRecord row, String name) throws IOException {
        return number(field(row,name),name);
    }

    private static void score(Path data, Path dir, List<String> warnings) throws IOException {
        int outside = 0, boundary = 0, nonfinite = 0;
        var seen = new HashSet<String>();
        try (var rows = open(data,"id","channel","ref","alt");
             var table = output(dir,"scores.tsv","id","channel","ref","alt","diff",
                     "logit_ref","logit_alt","logit","deepsea_effect")) {
            for (var row : rows) {
                String id = key(row);
                int c = channel(row);
                require(seen.add(id + "/" + c),"Duplicate id and channel at row " + row.getRecordNumber());
                double r = value(row,"ref"), a = value(row,"alt");
                if (r < 0 || r > 1 || a < 0 || a > 1) outside++;
                if (r == 0 || r == 1 || a == 0 || a == 1) boundary++;
                // Preserve the upstream division before log, including IEEE singularities.
                double lr = Math.log(r/(1-r)), la = Math.log(a/(1-a));
                double diff = a-r, logit = la-lr, effect = Math.abs(logit)*Math.abs(diff);
                if (!Double.isFinite(effect) || !Double.isFinite(logit) || !Double.isFinite(diff)) nonfinite++;
                table.printRecord(id,c,r,a,diff,lr,la,logit,effect);
            }
        }
        require(!seen.isEmpty(),"Supply at least one score pair");
        if (outside > 0) warnings.add(outside + " rows have scores outside [0,1]. Review the score scale before using log odds.");
        if (boundary > 0) warnings.add(boundary + " rows contain endpoints 0 or 1. Log odds are unbounded.");
        if (nonfinite > 0) warnings.add(nonfinite + " rows contain NaN or infinity. Inspect the source values and omit undefined transforms from downstream calculations.");
        try (var summary = output(dir,"summary.tsv","rows","outside","boundary","nonfinite")) {
            summary.printRecord(seen.size(),outside,boundary,nonfinite);
        }
    }

    private record Axis(double mean, double sd, double[] weights) {}

    private static Axis[] axes(Path basis) throws IOException {
        Axis[] axes = new Axis[CHANNELS];
        int i = 0;
        try (var rows = open(basis,"channel","mean","sd","pc1","pc2","pc3","pc4","pc5","pc6")) {
            for (var row : rows) {
                require(channel(row) == i+1,"Provide axes in channel order 1 to 919");
                double sd = value(row,"sd");
                require(sd > 0,"Provide a positive reference SD at channel " + (i+1));
                double[] weights = new double[PCS];
                for (int k = 0; k < PCS; k++) weights[k] = value(row,"pc" + (k+1));
                axes[i++] = new Axis(value(row,"mean"),sd,weights);
            }
        }
        require(i == CHANNELS,"Supply all 919 reference channels");
        return axes;
    }

    private static void project(Path data, Path basis, Path dir, List<String> warnings) throws IOException {
        Axis[] axes = axes(basis);
        var seen = new HashSet<String>();
        String current = "";
        double[] values = new double[PCS];
        int i = 0;
        long filled = 0;
        try (var rows = open(data,"id","channel","diff");
             var table = output(dir,"components.tsv","id","DeepSEA_PC_1","DeepSEA_PC_2","DeepSEA_PC_3",
                     "DeepSEA_PC_4","DeepSEA_PC_5","DeepSEA_PC_6")) {
            for (var row : rows) {
                String id = key(row);
                if (i == 0) {
                    require(seen.add(id),"Duplicate score block for " + id);
                    current = id;
                    Arrays.fill(values,0);
                }
                require(current.equals(id) && channel(row) == i+1,
                        "Supply each block in channel order 1 to 919. Check row " + row.getRecordNumber());
                Axis axis = axes[i];
                String raw = field(row,"diff");
                boolean missing = raw.equals("NA");
                if (missing) filled++;
                double x = missing ? 0 : number(raw,"diff");
                double z = (x - axis.mean)/axis.sd;
                require(Double.isFinite(z),"Nonfinite standardized value at row " + row.getRecordNumber());
                for (int k = 0; k < PCS; k++) values[k] += z*axis.weights[k];
                if (++i == CHANNELS) {
                    for (double v : values) require(Double.isFinite(v),"Projection overflow for " + current);
                    table.printRecord(current,values[0],values[1],values[2],values[3],values[4],values[5]);
                    i = 0;
                }
            }
        }
        require(i == 0 && !seen.isEmpty(),"Supply complete blocks with 919 channels");
        if (filled > 0) warnings.add(filled + " explicit NA values were filled with zero before standardization. Verify the missing score convention.");
        warnings.add("Confirm the supplied center, scale, channel order and principal axes match the scores. The program cannot verify their origin.");
        try (var summary = output(dir,"summary.tsv","blocks","channels","components","filled")) {
            summary.printRecord(seen.size(),CHANNELS,PCS,filled);
        }
    }
}
