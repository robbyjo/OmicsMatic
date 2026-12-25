/* SPDX-License-Identifier: GPL-3.0-only */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.fusion.FusionAssociation;
import org.jlinalg.fusion.FusionColocalization.Variant;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Read one dense locus at a time. All genotype and effect orientations are prealigned. */
final class FusionColocInputs {
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
    private final Map<Path,Pin> files = new LinkedHashMap<>();

    record Model(String panel, String id, String name, double n, String origin, Path variants, Path ld) {}
    record Locus(List<Variant> variants, double[] ld, boolean effects) {}
    private record Key(String panel, String id) {}

    private Path pin(Path path) throws IOException {
        Path key = path.toAbsolutePath().normalize();
        if (!files.containsKey(key)) files.put(key,Pin.read(key));
        files.get(key).check();
        return key;
    }

    void finish(Map<String,Object> manifest) throws IOException {
        var hashes = new LinkedHashMap<String,String>();
        for (Pin p : files.values()) {
            p.check();
            hashes.put(p.path().toString(),p.sha256());
        }
        manifest.put("sources_sha256",hashes);
    }

    private static String text(CSVRecord row, String key) throws IOException {
        String s = field(row,key);
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check whitespace in " + key + " on record " + row.getRecordNumber());
        return s;
    }

    private static double optional(CSVRecord row, String key) throws IOException {
        String s = text(row,key);
        return s.equals("NA") || s.equals("NaN") ? Double.NaN : number(s,key);
    }

    private Map<String,Double> sizes(Path file) throws IOException {
        Map<String,Double> result = new HashMap<>();
        try (var table = open(pin(file),TSV,"PANEL","N")) {
            for (var row : table) {
                String panel = text(row,"PANEL");
                if (result.put(panel,optional(row,"N")) != null)
                    throw new IOException("Duplicate panel sample size for " + panel);
            }
        }
        return result;
    }

    List<Model> read(Map<String,String> opts, List<String> warnings) throws IOException {
        var models = new ArrayList<Model>();
        var keys = new HashSet<Key>();
        Path path = pin(Path.of(FollowupSupport.required(opts,"models")));
        try (var table = open(path,TSV,"PANEL","ID","MODEL","variants","ld")) {
            boolean direct = table.getHeaderNames().contains("N");
            if (!direct && !opts.containsKey("panel-n"))
                throw new IOException("Supply N on each model or --panel-n with PANEL and N");
            if (direct && opts.containsKey("panel-n"))
                warnings.add("The N column overrides --panel-n, including rows with missing N.");
            Map<String,Double> lookup = direct ? Map.of() : sizes(Path.of(opts.get("panel-n")));
            for (var row : table) {
                String panel = text(row,"PANEL"), id = text(row,"ID"), model = text(row,"MODEL");
                if (!keys.add(new Key(panel,id))) throw new IOException("Duplicate PANEL and ID " + panel + " " + id);
                double n = direct ? optional(row,"N") : lookup.getOrDefault(panel,Double.NaN);
                String origin = direct ? "N" : "PANEL";
                if (Double.isNaN(n) && row.isMapped("N.tot")) {
                    n = optional(row,"N.tot");
                    origin = "N.tot";
                }
                if (Double.isNaN(n)) origin = "unavailable";
                models.add(new Model(panel,id,model,n,origin,
                        path.resolveSibling(text(row,"variants")),path.resolveSibling(text(row,"ld"))));
            }
        }
        if (models.isEmpty()) throw new IOException("No data rows in --models");
        return models;
    }

    Locus load(Model model, List<String> warnings) throws IOException {
        List<Variant> variants = new ArrayList<>();
        boolean effects;
        try (var table = open(pin(model.variants),TSV,"SNP","BP","Z","WEIGHT","top1")) {
            boolean beta = table.getHeaderNames().contains("BETA");
            boolean se = table.getHeaderNames().contains("SE");
            effects = beta && se;
            if (beta != se) warnings.add(model.panel + "/" + model.id + " has only one of BETA and SE. FUSION uses Z and GWAS N.");
            for (var row : table) {
                if (variants.size() >= FusionAssociation.MAX_VARIANTS)
                    throw new IOException("Too many matched SNPs. Use the original FUSION workflow for larger regions");
                String id = text(row,"SNP");
                if (id.equals("NA")) throw new IOException("Missing SNP identifier");
                double sd = effects ? optional(row,"SE") : Double.NaN;
                if (sd <= 0) throw new IOException("SE must be positive for " + id);
                variants.add(new Variant(id,positive(text(row,"BP"),"BP"),optional(row,"Z"),
                        optional(row,"WEIGHT"),optional(row,"top1"),effects ? optional(row,"BETA") : Double.NaN,sd));
            }
        }
        int n = variants.size();
        if (n == 0) throw new IOException("Empty variant table for " + model.id);
        double[] ld = new double[n*n];
        try (var table = open(pin(model.ld),TSV,"SNP")) {
            var header = table.getHeaderNames();
            if (header.size() != n+1 || !header.get(0).equals("SNP"))
                throw new IOException("Expected a square LD matrix with SNP as the first header");
            for (int j = 0; j < n; j++)
                if (!header.get(j+1).equals(variants.get(j).id()))
                    throw new IOException("LD column order differs from the SNP table at column " + (j+2));
            int i = 0;
            for (var row : table) {
                if (i >= n || !text(row,"SNP").equals(variants.get(i).id()))
                    throw new IOException("LD row order differs from the SNP table at row " + (i+1));
                for (int j = 0; j < n; j++) ld[i*n+j] = number(row.get(j+1),"LD correlation");
                i++;
            }
            if (i != n) throw new IOException("Incomplete LD matrix for " + model.id);
        }
        return new Locus(variants,ld,effects);
    }
}
