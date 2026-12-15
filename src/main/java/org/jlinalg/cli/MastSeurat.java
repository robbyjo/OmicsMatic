/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class MastSeurat {
    private MastSeurat() {}

    static final Set<String> OPTIONS = Set.of("object", "ident-1", "ident-2", "assay", "group-by",
            "latent", "slot", "logfc-threshold", "min-pct", "only-positive", "expected-version",
            "expected-seurat", "rscript", "timeout", "out");
    static final String HELP = """
            mast markers-original --object PREPARED.rds --ident-1 GROUP [--ident-2 REFERENCE] --out NEW
              Calls Seurat::FindMarkers with test.use=MAST. Omit ident-2 to compare with remaining cells.
              Optional --assay, --group-by and --latent age,pc1,pc2 select object metadata and assay.
              --slot data|counts|scale.data, --logfc-threshold (including -Inf), --min-pct and
              --only-positive select marker filters. Omitted filters use the installed Seurat defaults.
              --expected-seurat and --expected-version pin Seurat and MAST. Supply a compatible --rscript.
              markers.tsv preserves the original fold-change and P-value columns.
            """;

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        Path object = Path.of(FollowupSupport.required(options, "object")).toAbsolutePath().normalize();
        var pin = Impute5Original.Pin.read(object);
        var spec = new LinkedHashMap<String,Object>();
        spec.put("object", object.toString());
        spec.put("ident_1", FollowupSupport.required(options, "ident-1"));
        for (String name : List.of("ident-2", "assay", "group-by", "expected-seurat", "expected-version")) {
            if (options.containsKey(name)) spec.put(name.replace('-', '_'), FollowupSupport.required(options, name));
        }
        if (options.containsKey("latent")) {
            String[] fields = options.get("latent").split(",", -1);
            for (String field : fields) {
                if (!field.matches("[A-Za-z][A-Za-z0-9._]*"))
                    throw new IOException("Use comma-separated syntactic metadata column names for --latent");
            }
            if (Arrays.stream(fields).distinct().count() != fields.length) throw new IOException("Repeated latent variable");
            spec.put("latent", Arrays.asList(fields));
        }
        if (options.containsKey("slot")) {
            String slot = options.get("slot");
            if (!Set.of("data", "counts", "scale.data").contains(slot)) throw new IOException("Choose data, counts or scale.data for --slot");
            spec.put("slot", slot);
        }
        if (options.containsKey("logfc-threshold")) {
            String value = options.get("logfc-threshold");
            if (!value.equals("-Inf")) PhmTables.number(value, "logfc-threshold");
            spec.put("logfc_threshold", value);
        }
        if (options.containsKey("min-pct")) {
            double pct = PhmTables.number(options.get("min-pct"), "min-pct");
            if (pct < 0 || pct > 1) throw new IOException("Use a --min-pct in [0,1]");
            spec.put("min_pct", pct);
        }
        if (options.containsKey("only-positive"))
            spec.put("only_positive", FollowupSupport.bool(options, "only-positive", false));
        MastOriginal.executeWorker("markers.R", spec, options, out);
        pin.check();
        try (var input = Files.newBufferedReader(out.resolve("runtime.json"))) {
            var runtime = JsonParser.parseReader(input).getAsJsonObject();
            int expected = runtime.get("returned").getAsInt();
            try (var table = PhmTables.open(out.resolve("markers.tsv"), "feature")) {
                if (expected > 0 && !table.getHeaderNames().containsAll(List.of("p_val", "p_val_adj")))
                    throw new IOException("Incomplete MAST marker output");
                int count = 0;
                for (var row : table) {
                    if (!row.isConsistent() || row.get("feature").isEmpty()) throw new IOException("Malformed MAST marker row");
                    count++;
                }
                if (count != expected) throw new IOException("Incomplete returned marker table");
            }
            for (var item : runtime.getAsJsonArray("warnings")) warnings.add(item.getAsString());
            for (String key : List.of("seurat_version", "mast_version", "assay"))
                manifest.put(key, runtime.get(key).getAsString());
            manifest.put("returned_marker_rows", expected);
            manifest.put("object_sha256", pin.sha256());
        }
    }
}
