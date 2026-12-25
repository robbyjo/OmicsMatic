/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.singlecell.ScanpyEmbeddingDensity;
import org.jlinalg.singlecell.ScanpyEmbeddingDensity.Profile;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class ScanpyDensityCli {
    private ScanpyDensityCli() {}

    static final String HELP = """
            scanpy-tools embedding-density (--h5ad CELLS.h5ad | --coordinates COORDS.tsv) --out NEW
              Compute two-dimensional Gaussian KDE at existing cell coordinates in Java.
              [--basis umap] [--components 1,2] [--groupby COLUMN] [--key-added NAME]
              [--profile 1.13.0|1.10.4] Choose Scanpy behavior (default 1.13.0).
              H5AD requires dense /obsm coordinates. TSV[.gz] requires cell and ordered dimensions.
              For grouped TSV include COLUMN, leave missing groups empty and optionally provide
              --categories LEVELS.tsv with a category column for ordering and unused groups.
              Read density.tsv, groups.tsv, params.json and WARNINGS.md when present.
              Scaling is separate per group. Missing groups get zero with status UNASSIGNED.
              Small or singular groups yield NaN with warnings in 1.13.0 and fail in 1.10.4.
              Cost is quadratic per group. See docs/literature/scanpy-density.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && args[0].equals("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = FollowupSupport.options(args,Set.of("h5ad","coordinates","categories","out","basis",
                    "components","groupby","key-added","profile"));
            return VariantScoreAnalysis.execute("scanpy-tools","embedding-density",o,out,err,
                    (dir,meta,warnings) -> analyze(o,dir,meta,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See scanpy-tools embedding-density --help.");
            return 2;
        }
    }

    private static String name(String value) {
        if (value.isBlank() || value.chars().anyMatch(Character::isISOControl))
            throw new IllegalArgumentException("Use nonblank names without control characters");
        return value;
    }

    private static void analyze(Map<String,String> o, Path dir, Map<String,Object> meta, List<String> warnings)
            throws Exception {
        boolean h5ad = o.containsKey("h5ad");
        if (h5ad == o.containsKey("coordinates"))
            throw new IllegalArgumentException("Supply exactly one of --h5ad or --coordinates");
        String groupby = o.containsKey("groupby") ? name(o.get("groupby")) : null;
        if (o.containsKey("categories") && (h5ad || groupby == null))
            throw new IllegalArgumentException("Use --categories only with --coordinates and --groupby");
        String version = o.getOrDefault("profile","1.13.0");
        Profile profile = switch (version) {
            case "1.13.0" -> Profile.SCANPY_1_13_0;
            case "1.10.4" -> Profile.SCANPY_1_10_4;
            default -> throw new IllegalArgumentException("Choose --profile 1.13.0 or 1.10.4");
        };
        String basis = name(o.getOrDefault("basis","umap")).toLowerCase(Locale.ROOT);
        if (basis.equals("fa")) basis = "draw_graph_fa";
        String key = name(o.getOrDefault("key-added",basis + "_density" + (groupby == null ? "" : "_" + groupby)));
        String[] components = o.getOrDefault("components","1,2").split(",",-1);
        if (components.length != 2) throw new IllegalArgumentException("Supply --components as two comma-separated integers");
        int[] pair = {Integer.parseInt(components[0].strip()),Integer.parseInt(components[1].strip())};
        String source = h5ad ? "h5ad" : "coordinates";
        Pin coords = input(o,source);
        Pin categories = o.containsKey("categories") ? input(o,"categories") : null;
        meta.put("engine","native-java-embedding-density");
        meta.put("profile",version);
        meta.put("input_sha256",categories == null ? Map.of(source,coords.sha256())
                : Map.of(source,coords.sha256(),"categories",categories.sha256()));
        ScanpyDensityInput data = h5ad
                ? ScanpyDensityInput.h5ad(coords.path(),basis,pair,groupby,profile == Profile.SCANPY_1_13_0)
                : ScanpyDensityInput.tsv(coords.path(),basis,pair,groupby,categories == null ? null : categories.path());
        var result = ScanpyEmbeddingDensity.compute(data.x(),data.y(),data.codes(),data.levels().size(),profile);
        int reliable = 0;
        try (var groups = output(dir,"groups.tsv","code","group","cells","scott_factor","raw_min","raw_max","status")) {
            for (var g : result.groups()) {
                String label = data.levels().get(g.code());
                groups.printRecord(g.code(),label,g.size(),g.factor(),g.minimum(),g.maximum(),g.status());
                String action = switch (g.status()) {
                    case OK -> null;
                    case TOO_FEW -> "Density is NaN. Check category membership and supply at least three cells.";
                    case SINGULAR -> "Density is NaN. Check the rank of the selected coordinates.";
                    case CONSTANT -> "Density is NaN. Raw densities have zero range.";
                    case UNSTABLE_RANGE -> "Nearly equal raw values amplify rounding. Do not interpret the scaled ordering.";
                    case ILL_CONDITIONED -> "Check nearly collinear coordinates before interpreting any values.";
                };
                if (action == null) reliable++;
                else warnings.add("WARNING " + g.status() + " for "
                        + (groupby == null ? "the embedding" : "group " + g.code() + " (" + label + ")") + ". " + action);
            }
        }
        if (result.unassigned() > 0)
            warnings.add("WARNING UNASSIGNED. " + result.unassigned()
                    + " cells lack a group. Their initialized zero is not a density estimate. Verify group labels.");
        if (reliable == 0) warnings.add("NO_RESULT. No group has a stable scaled estimate. Inspect groups.tsv.");
        try (var cells = output(dir,"density.tsv","cell","group","raw_density","density","status")) {
            for (int i=0; i<data.cells().length; i++) {
                int code = data.codes()[i];
                cells.printRecord(data.cells()[i],code < 0 ? "" : data.levels().get(code),
                        result.raw()[i],result.density()[i],code < 0 ? "UNASSIGNED" : result.groups().get(code).status());
            }
        }
        Map<String,Object> params = new LinkedHashMap<>();
        params.put("key",key);
        params.put("covariate",groupby);
        params.put("components",List.of(pair[0],pair[1]));
        params.put("basis",basis);
        params.put("embedding",data.embedding());
        params.put("zero_based_columns",List.of(data.first(),data.second()));
        params.put("profile",version);
        Files.write(dir.resolve("params.json"),RsemJson.bytes(params));
        meta.put("cells",data.cells().length);
        meta.put("stable_groups",reliable);
        meta.put("unassigned",result.unassigned());
        coords.check();
        if (categories != null) categories.check();
    }
}
