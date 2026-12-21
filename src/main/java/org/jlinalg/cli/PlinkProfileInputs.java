/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.genetics.PlinkBedDataset;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.Impute5Original.Pin;

/** Exact, case-sensitive PLINK model and sample identifiers. */
final class PlinkProfileInputs {
    private PlinkProfileInputs() {}
    static final Pattern SPACE = Pattern.compile("[ \t]+");
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    record Model(String name, Pin file, int id, int allele, int beta, boolean header) {}
    private record Id(String fid, String iid) {}

    static final class Weight {
        final int line;
        final String allele;
        final double value;
        boolean seen;
        Weight(int line, String allele, double value) {
            this.line = line;
            this.allele = allele;
            this.value = value;
        }
    }

    private static Model model(String name, Path path, String columns, String header) throws IOException {
        if (name.isBlank() || !name.equals(name.strip()) || name.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply a nonempty model name without padding or control characters");
        String[] keys = columns.split(",", -1);
        if (keys.length != 3) throw new IOException("Supply three one-based column indices, e.g. 2,4,6");
        int[] c = new int[3];
        for (int i = 0; i < c.length; i++)
            c[i] = PhmTables.positive(keys[i], "score column") - 1;
        if (c[0] == c[1] || c[0] == c[2] || c[1] == c[2]) throw new IOException("Use three distinct columns");
        boolean skip = PhmTables.flag(Map.of("header", header), "header", false);
        return new Model(name, Pin.read(path.toAbsolutePath().normalize()), c[0], c[1], c[2], skip);
    }

    static List<Model> models(Map<String,String> opts, Map<String,Object> manifest) throws IOException {
        if (!opts.containsKey("models")) {
            return List.of(model("score", Path.of(required(opts, "weights")),
                    opts.getOrDefault("columns", "1,2,3"), opts.getOrDefault("header", "false")));
        }
        if (opts.containsKey("weights") || opts.containsKey("columns") || opts.containsKey("header"))
            throw new IOException("With --models define weights, columns and header in the manifest only");
        Pin source = PhmTables.input(opts, "models");
        var list = new ArrayList<Model>();
        var names = new HashSet<String>();
        try (var reader = textReader(source.path())) {
            if (!"model\tweights\tcolumns\theader".equals(reader.readLine()))
                throw new IOException("Expected tab-separated model, weights, columns, header in that order");
            for (String line; (line = reader.readLine()) != null;) {
                String[] v = line.split("\t", -1);
                if (v.length != 4 || v[1].isBlank() || !v[1].equals(v[1].strip()))
                    throw new IOException("Supply four fields at model row " + (list.size() + 2));
                if (!names.add(v[0])) throw new IOException("Duplicate model " + v[0]);
                list.add(model(v[0], source.path().resolveSibling(v[1]), v[2], v[3]));
            }
        }
        source.check();
        manifest.put("models_sha256", source.sha256());
        if (list.isEmpty()) throw new IOException("Supply at least one model");
        return list;
    }

    static int[] cohort(List<PlinkBedDataset.Sample> samples, Map<String,String> options,
                        Map<String,Object> manifest, List<String> warnings) throws IOException {
        var ids = new HashSet<Id>();
        if (options.containsKey("keep")) {
            var source = PhmTables.input(options, "keep");
            try (var in = textReader(source.path())) {
                for (String line; (line = in.readLine()) != null;) {
                    if (line.isBlank()) continue;
                    String[] v = SPACE.split(line.strip());
                    if (v.length != 2 || !ids.add(new Id(v[0], v[1])))
                        throw new IOException("Supply unique FID IID pairs without a header in --keep");
                }
            }
            source.check();
            manifest.put("keep_sha256", source.sha256());
        }
        int[] index = new int[samples.size()];
        int n = 0;
        for (int i = 0; i < samples.size(); i++) {
            var s = samples.get(i);
            if (!options.containsKey("keep") || ids.remove(new Id(s.familyId(), s.individualId())))
                index[n++] = i;
        }
        if (n == 0) throw new VariantScoreAnalysis.Unavailable("No FID/IID pairs retained. Check --keep against the FAM");
        if (!ids.isEmpty()) warnings.add(ids.size() + " keep pairs were absent. Check both FID and IID.");
        return Arrays.copyOf(index, n);
    }

    static Map<String,Weight> weights(Model model) throws IOException {
        var all = new LinkedHashMap<String,Weight>();
        int last = Math.max(model.id, Math.max(model.allele, model.beta));
        boolean header = model.header;
        int line = 0;
        try (var in = textReader(model.file.path())) {
            for (String s; (s = in.readLine()) != null;) {
                line++;
                if (s.isBlank()) continue;
                if (header) { header = false; continue; }
                String[] fields = SPACE.split(s.strip());
                if (fields.length <= last) throw new IOException("Check score columns at line " + line);
                String id = fields[model.id], allele = fields[model.allele], value = fields[model.beta];
                if (id.equals(".") || id.equals("0") || allele.equals("0") || allele.equals(".")
                        || id.indexOf('\uFFFD') >= 0 || allele.indexOf('\uFFFD') >= 0)
                    throw new IOException("Invalid variant ID or allele at weight line " + line);
                if (!NUMBER.matcher(value).matches()) throw new IOException("Check weight at line " + line);
                double beta = PhmTables.number(value, "weight at line " + line);
                if (beta == 0 && new java.math.BigDecimal(value).signum() != 0)
                    throw new IOException("Weight underflow at line " + line);
                if (all.putIfAbsent(id, new Weight(line, allele, beta)) != null)
                    throw new IOException("Duplicate weight ID " + id + " at line " + line);
            }
        }
        model.file.check();
        if (all.isEmpty()) throw new IOException("No weights for " + model.name);
        return all;
    }
}
