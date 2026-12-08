/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class IbisCli {
    private IbisCli() {}
    static final String RELEASE = "664c53088181dd4b5b1b246a9ab69456d42b202c";
    static final String HELP = """
        ibis add-map --markers FILE.bim|FILE.map (--map HAPMAP | --map-list FILES) --out NEW
            [--unit morgan|cm] [--map-header true|false]
        ibis map-length (--markers FILE | --marker-list FILES) --out NEW [--unit auto|morgan|cm]
        ibis evaluate --truth REFERENCE --calls INFERRED --out NEW [--overlap 0.5] [--fam MATCHED.fam]
        ibis coefficients --fam FILE (--segments SEG | --segment-list FILES) --map-length-cm N --out NEW [--id-mode auto|iid|family]
            Inputs may be native headered TSV, original SEG or little-endian BSEG. Gzip is supported.
            A file list contains one path per line, relative to the list. Use genome-wide map length in cM.
        """ + IbisNative.HELP + IbisOriginal.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        if (op.equals("detect")) return IbisNative.run(args, out, err);
        if (op.equals("original")) return IbisOriginal.run(op, rest, out, err);
        try {
            Set<String> keys = switch (op) {
                case "add-map" -> Set.of("markers", "map", "map-list", "map-header", "unit", "out");
                case "evaluate" -> Set.of("truth", "calls", "overlap", "fam", "out");
                case "map-length" -> Set.of("markers", "marker-list", "unit", "out");
                case "coefficients" -> Set.of("fam", "segments", "segment-list", "map-length-cm", "id-mode", "out");
                default -> throw new IllegalArgumentException("Unknown IBIS command " + op);
            };
            Map<String,String> opts = options(rest, keys);
            List<String> warnings = new ArrayList<>();
            int[] exit = {0};
            externalTransaction(opts, "ibis " + op, (dir, manifest) -> {
                Path products = Files.createDirectory(dir.resolve("products"));
                manifest.put("ibis_source_commit", RELEASE);
                try {
                    switch (op) {
                        case "evaluate" -> IbisEvaluation.write(opts, products, manifest, warnings);
                        case "add-map" -> IbisMap.apply(opts, products, manifest, warnings);
                        case "map-length" -> IbisMap.measure(opts, products, manifest, warnings);
                        case "coefficients" -> IbisCoefficients.write(opts, products, manifest, warnings);
                    }
                } catch (NoSuchFileException e) {
                    exit[0] = 3;
                    warnings.add("SKIP3. Missing input " + e.getFile() + ". Restore this file and rerun in a new output directory.");
                } catch (IOException | IllegalArgumentException e) {
                    exit[0] = 2;
                    warnings.add("FAIL2. " + e.getMessage() + ". Correct the input and rerun in a new output directory.");
                }
                if (exit[0] == 0) try (var files = Files.list(products)) {
                    for (Path p : files.toList()) Files.move(p, dir.resolve(p.getFileName()));
                }
                removeTree(products);
                String status = exit[0] == 3 ? "skipped" : exit[0] == 2 ? "failed"
                        : warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status", status);
                manifest.put("warnings", warnings);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + exit[0] + "}\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),
                        "# IBIS " + status + "\n\n" + String.join("\n\n", warnings) + "\n");
            });
            warnings.forEach(err::println);
            if (exit[0] == 0) out.println("Wrote IBIS " + op + " results to " + opts.get("out"));
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See ibis --help.");
            return 2;
        }
    }

    static List<Path> inputs(Map<String,String> opts, String single, String list) throws IOException {
        if (opts.containsKey(single) == opts.containsKey(list))
            throw new IOException("Choose exactly one of --" + single + " and --" + list);
        if (opts.containsKey(single)) return List.of(Path.of(required(opts, single)));
        Path file = Path.of(required(opts, list)).toAbsolutePath();
        List<Path> paths = new ArrayList<>();
        Set<Path> unique = new HashSet<>();
        try (var reader = Files.newBufferedReader(file)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                Path p = file.getParent().resolve(line.strip()).toRealPath();
                if (!unique.add(p)) throw new IOException("Duplicate input in --" + list + ": " + p);
                paths.add(p);
            }
        }
        if (paths.isEmpty()) throw new IOException("Empty --" + list);
        return paths;
    }
}
