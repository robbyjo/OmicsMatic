/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Checks the named scientific products, including failures masked by the historical Bash driver. */
final class BridgePrsResults {
    private BridgePrsResults() {}

    static void inspect(Path stage, List<BridgePrsInputs.Population> populations, BridgePrsOriginal.Release release,
                        Map<String,Object> result,
                        List<String> warnings) throws IOException {
        Path dir = stage.resolve("original");
        int warningLines = 0;
        try (BufferedReader reader = Files.newBufferedReader(stage.resolve("runtime.log"))) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.startsWith("Error in ") || line.startsWith("Error:") || line.startsWith("Error :")
                        || line.equals("Execution halted") || line.contains("Error in scheduled core"))
                    throw new IOException("An upstream stage failed despite the driver exit status: " + line);
                if (line.startsWith("Warning") || line.contains("encountered errors in user code")) warningLines++;
            }
        }
        String pop1 = populations.get(0).name(), pop2 = populations.get(1).name();
        for (String name : List.of(pop1 + "_stage1", pop2 + "_stage1", pop2 + "_stage2")) {
            data(dir.resolve(name + "_best_model_params.dat"));
            data(dir.resolve(name + "_best_pred_test.dat"));
        }
        Path weights = dir.resolve(pop2 + "_weighted_combined_snp_weights.dat");
        var counters = new LinkedHashMap<String,Long>();
        counters.put("variant_weights", numericRows(weights, "snp effect.allele ref.allele effect", 3));
        if (populations.get(1).validation() != null) {
            Path scores = dir.resolve(pop2 + "_weighted_combined_preds.dat");
            counters.put("validation_predictions", numericRows(scores, release.scoreHeader(), 1));
            Path estimates = dir.resolve(pop2 + "_weighted_combined_var_explained.txt");
            try (var in = Files.newBufferedReader(data(estimates))) {
                String header = in.readLine();
                if (!"---,Prob,Est,2.5%,97.5%,cv.dev,cv.dev.sd".equals(header))
                    throw new IOException("Unexpected BridgePRS validation summary header: " + header);
                for (String label : List.of("Stage1","Stage2","Stage1+2","Weighted")) {
                    String line = in.readLine();
                    String[] fields = line == null ? new String[0] : line.split(",", -1);
                    if (fields.length != 7 || !fields[0].equals(label))
                        throw new IOException("Missing validation summary for " + label);
                    for (int i=1; i<fields.length; i++) {
                        if (fields[i].equals("NA") || fields[i].equals("NaN") || fields[i].equals("Inf") || fields[i].equals("-Inf"))
                            warnings.add("Original validation summary reports " + fields[i] + " for " + label + " field "
                                    + header.split(",")[i] + ". Inspect phenotype variability and resampling before interpreting this estimate.");
                        else finite(fields[i], estimates);
                    }
                }
                if (in.readLine() != null) throw new IOException("Unexpected extra rows in the validation summary");
            }
        }
        if (warningLines > 0) warnings.add("The original software emitted " + warningLines
                + " warning lines. Review runtime.log for PLINK and R diagnostics, including discarded variants or fit warnings.");
        result.put("products", counters);
        result.put("weight_file", "original/" + weights.getFileName());
    }
    private static Path data(Path path) throws IOException {
        if (!Files.isRegularFile(path) || Files.size(path) == 0) throw new IOException("Missing original product " + path.getFileName());
        return path;
    }
    private static long numericRows(Path path, String header, int firstNumeric) throws IOException {
        long rows = 0;
        int columns = header.split(" ").length;
        try (BufferedReader in = Files.newBufferedReader(data(path))) {
            String actual = in.readLine();
            if (actual == null || !header.equals(actual.strip().replaceAll("\\s+", " ")))
                throw new IOException("Unexpected original header in " + path.getFileName() + ": " + actual);
            String line;
            while ((line = in.readLine()) != null) {
                String[] fields = line.strip().split("\\s+");
                if (fields.length != columns) throw new IOException("Invalid original row in " + path.getFileName());
                for (int i=firstNumeric; i<columns; i++) finite(fields[i], path);
                rows++;
            }
        }
        if (rows == 0) throw new IOException("Original product has no data rows: " + path.getFileName());
        return rows;
    }
    private static void finite(String token, Path file) throws IOException {
        try {
            if (Double.isFinite(Double.parseDouble(token))) return;
        } catch (NumberFormatException ignored) { /* report the original token and product */ }
        throw new IOException("Invalid numeric result " + token + " in " + file.getFileName());
    }
}
