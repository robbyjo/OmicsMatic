/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;

final class VariantScoreAnalysis {
    private VariantScoreAnalysis() {}

    static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }

    interface Analysis {
        void run(Path products, Map<String,Object> manifest, List<String> warnings) throws Exception;
    }

    static int execute(String tool, String operation, Map<String,String> options, PrintStream out, PrintStream err, Analysis analysis) {
        try {
            var warnings = new ArrayList<String>();
            int[] code = {0};
            FollowupSupport.externalTransaction(options, tool.toLowerCase(Locale.ROOT) + " " + operation, (root, manifest) -> {
                Path work = Files.createDirectory(root.resolve("work"));
                try {
                    analysis.run(work, manifest, warnings);
                } catch (Unavailable | NoSuchFileException ex) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + ex.getMessage() + ". Restore the indicated prerequisite and retry in a new output directory.");
                } catch (InterruptedException ex) {
                    Thread.currentThread().interrupt();
                    throw ex;
                } catch (Exception ex) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + ex.getMessage() + ". Check the input, assembly and options, then retry in a new output directory.");
                }
                if (code[0] == 0) {
                    try (var files = Files.list(work)) {
                        for (Path file : files.toList()) Files.move(file, root.resolve(file.getFileName()));
                    }
                }
                FollowupSupport.removeTree(work);
                String status = switch (code[0]) {
                    case 3 -> "skipped";
                    case 2 -> "failed";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings";
                };
                manifest.put("analysis_status", status);
                manifest.put("warnings", warnings);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                if (!warnings.isEmpty()) Files.writeString(root.resolve("WARNINGS.md"),
                        "# " + tool + " " + status + "\n\n" + String.join("\n\n", warnings) + "\n");
            });
            warnings.forEach(err::println);
            if (code[0] == 0) out.println("Wrote " + tool + " " + operation + " to " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See " + tool.toLowerCase(Locale.ROOT) + " --help.");
            return 2;
        }
    }

    record TableWriter(java.io.BufferedWriter writer) implements AutoCloseable {
        void printRecord(Object... fields) throws IOException {
            for (int i=0;i<fields.length;i++) {
                CSVFormat.TDF.print(fields[i],writer,i==0);
            }
            writer.write('\n');
        }
        @Override public void close() throws IOException { writer.close(); }
    }

    static TableWriter output(Path directory, String file, String... header) throws IOException {
        var table = new TableWriter(Files.newBufferedWriter(directory.resolve(file)));
        try { table.printRecord((Object[])header); return table; }
        catch (IOException ex) { table.close(); throw ex; }
    }

    static double score(String text) throws IOException {
        double value = text.strip().equals(".") ? Double.NaN : IntogenTables.numeric(text);
        if (Double.isInfinite(value)) throw new IOException("Infinite score: " + text);
        return value;
    }
}
