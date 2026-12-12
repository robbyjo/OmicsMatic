/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import org.jlinalg.network.PyWgcnaNetwork;

final class PyWgcnaNetworkCli {
    private PyWgcnaNetworkCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.stream(args).anyMatch(a -> a.equals("--help") || a.equals("-h"))) {
            out.println("pywgcna network --expression SAMPLES_BY_GENES.tsv[.gz] --power NUMBER --out NEW_DIR");
            out.println("  --network-type unsigned|signed|\"signed hybrid\" (default unsigned)");
            out.println("  --tom-type unsigned|signed (default signed)  --tom-denom min|mean (default min)");
            out.println("Use prepared expression with header sample followed by unique gene IDs. Writes adjacency.tsv, tom.tsv and connectivity.tsv.");
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("expression","power","network-type","tom-type","tom-denom","out"));
            return VariantScoreAnalysis.execute("PyWGCNA", "network", options, out, err, (products, manifest, warnings) -> {
                Path path = Path.of(FollowupSupport.required(options,"expression"));
                double power = Double.parseDouble(FollowupSupport.required(options,"power"));
                String networkType = options.getOrDefault("network-type","unsigned");
                String tomType = options.getOrDefault("tom-type","signed");
                String tomDenom = options.getOrDefault("tom-denom","min");
                var network = switch (networkType) {
                    case "unsigned" -> PyWgcnaNetwork.Network.UNSIGNED;
                    case "signed" -> PyWgcnaNetwork.Network.SIGNED;
                    case "signed hybrid" -> PyWgcnaNetwork.Network.SIGNED_HYBRID;
                    default -> throw new IllegalArgumentException("Choose unsigned, signed, or signed hybrid for --network-type");
                };
                var tom = switch (tomType) {
                    case "signed" -> PyWgcnaNetwork.Tom.SIGNED;
                    case "unsigned" -> PyWgcnaNetwork.Tom.UNSIGNED;
                    default -> throw new IllegalArgumentException("Choose signed or unsigned for --tom-type");
                };
                var denominator = switch (tomDenom) {
                    case "min" -> PyWgcnaNetwork.Denominator.MIN;
                    case "mean" -> PyWgcnaNetwork.Denominator.MEAN;
                    default -> throw new IllegalArgumentException("Choose min or mean for --tom-denom");
                };
                Expression matrix = readExpression(path);
                var result = PyWgcnaNetwork.calculate(matrix.values(), power, network, tom, denominator);
                writeMatrix(products, "adjacency.tsv", matrix.genes(), result.adjacency());
                writeMatrix(products, "tom.tsv", matrix.genes(), result.overlap());
                try (var table = VariantScoreAnalysis.output(products,"connectivity.tsv","gene","connectivity")) {
                    for (int i = 0; i < matrix.genes().size(); i++) {
                        table.printRecord(matrix.genes().get(i), result.connectivity()[i]);
                    }
                }
                if (result.undefinedGenes() > 0) {
                    warnings.add(result.undefinedGenes() + " gene(s) have undefined Pearson correlations. "
                            + "Inspect missing values and constant expression. Adjacencies follow the supplied power, "
                            + "and the source TOM calculation assigns zero to undefined edges.");
                }
                manifest.put("reference_package","PyWGCNA 2.2.1");
                manifest.put("expression_sha256", FollowupSupport.hash(path));
                manifest.put("samples",matrix.values().length);
                manifest.put("genes",matrix.genes().size());
                manifest.put("power",power);
                manifest.put("network_type",networkType);
                manifest.put("tom_type",tomType);
                manifest.put("tom_denom",tomDenom);
                manifest.put("undefined_genes",result.undefinedGenes());
                manifest.put("undefined_adjacency_entries",result.undefinedAdjacencies());
            });
        } catch (RuntimeException e) {
            err.println("FAIL2. " + e.getMessage() + ". See pywgcna network --help.");
            return 2;
        }
    }

    private record Expression(List<String> genes, double[][] values) {}

    private static Expression readExpression(Path path) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("The expression TSV is empty");
            String[] fields = header.split("\\t", -1);
            if (!fields[0].equals("sample") || fields.length < 3) {
                throw new IOException("Expected header sample followed by at least two gene IDs");
            }
            List<String> genes = Arrays.asList(fields).subList(1, fields.length);
            if (genes.stream().anyMatch(String::isBlank) || new HashSet<>(genes).size() != genes.size()) {
                throw new IOException("Provide distinct, nonblank gene identifiers");
            }
            List<double[]> rows = new ArrayList<>();
            Set<String> samples = new HashSet<>();
            for (String line; (line = reader.readLine()) != null;) {
                String[] values = line.split("\\t", -1);
                int lineNumber = rows.size() + 2;
                if (values.length != fields.length) throw new IOException("Unexpected field count at line " + lineNumber);
                if (values[0].isBlank() || !samples.add(values[0])) {
                    throw new IOException("Missing or duplicate sample identifier at line " + lineNumber);
                }
                double[] row = new double[genes.size()];
                for (int i = 0; i < row.length; i++) {
                    String value = values[i + 1].trim();
                    try {
                        row[i] = switch (value.toLowerCase(Locale.ROOT)) {
                            case "", "na", "nan" -> Double.NaN;
                            case "inf", "+inf", "infinity", "+infinity" -> Double.POSITIVE_INFINITY;
                            case "-inf", "-infinity" -> Double.NEGATIVE_INFINITY;
                            default -> Double.parseDouble(value);
                        };
                    } catch (NumberFormatException e) {
                        throw new IOException("Invalid expression for gene " + genes.get(i) + " at line " + lineNumber, e);
                    }
                }
                rows.add(row);
            }
            return new Expression(genes, rows.toArray(double[][]::new));
        }
    }

    private static void writeMatrix(Path products, String name, List<String> genes, double[] matrix) throws IOException {
        String[] header = new String[genes.size() + 1];
        header[0] = "gene";
        for (int i = 0; i < genes.size(); i++) header[i + 1] = genes.get(i);
        try (var table = VariantScoreAnalysis.output(products, name, header)) {
            Object[] row = new Object[header.length];
            for (int i = 0; i < genes.size(); i++) {
                row[0] = genes.get(i);
                for (int j = 0; j < genes.size(); j++) row[j + 1] = matrix[i * genes.size() + j];
                table.printRecord(row);
            }
        }
    }
}
