/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** Scores held-out conformal intervals using TISSUE's group_conformalize_from_intermediate. */
final class TissueEvaluate {
    private TissueEvaluate() {}

    static final String HELP = """
            evaluate --intervals TABLE.tsv[.gz] --out NEW
              Columns: cell, gene, alpha, observed, predicted, uncertainty, lower, upper, and optional fold.
              Assign each held-out gene to one fold. Supply the same cell/gene keys at each alpha.
              Writes coverage.tsv (overall/fold/gene/cell) and calibration-error.tsv (absolute-error area).
              Uses strict interval endpoints and TISSUE's nonzero observed/predicted/uncertainty mask.
            """;

    private static final class Counts {
        long rows, eligible, covered, missingBounds, finiteWidths;
        double widthSum;

        void add(boolean use, boolean inside, boolean missing, double width) {
            rows++;
            if (!use) return;
            eligible++;
            if (inside) covered++;
            if (missing) missingBounds++;
            if (Double.isFinite(width)) {
                finiteWidths++;
                widthSum += width;
            }
        }

        double coverage() { return (double) covered / eligible; }
    }

    private static final class Level {
        final Counts all = new Counts();
        final Map<String,Counts> genes = new LinkedHashMap<>(), cells = new LinkedHashMap<>(), folds = new LinkedHashMap<>();
        final Map<String,BitSet> pairs = new HashMap<>();
    }

    private record Stratum(String kind, String id) {}

    static void run(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path path = Path.of(FollowupSupport.required(options, "intervals"));
        manifest.put("intervals_sha256", FollowupSupport.hash(path));
        var levels = new TreeMap<Double,Level>();
        var cellIds = new HashMap<String,Integer>();
        var geneFolds = new HashMap<String,String>();
        boolean incomplete = false;
        try (var file = FollowupSupport.textReader(path); var csv = CSVFormat.TDF.parse(file)) {
            var records = csv.iterator();
            if (!records.hasNext()) throw new IOException("Empty interval table.");
            var header = records.next();
            var columns = new HashMap<String,Integer>();
            for (int i = 0; i < header.size(); i++)
                if (columns.put(header.get(i), i) != null) throw new IOException("Repeated interval column: "+header.get(i));
            for (String name : List.of("cell","gene","alpha","observed","predicted","uncertainty","lower","upper"))
                if (!columns.containsKey(name)) throw new IOException("Missing interval column: "+name);
            while (records.hasNext()) {
                CSVRecord row = records.next();
                if (row.size() != header.size()) throw new IOException("Unexpected width on interval record "+row.getRecordNumber());
                String cell = id(row,columns.get("cell")), gene = id(row,columns.get("gene"));
                String fold = columns.containsKey("fold") ? id(row,columns.get("fold")) : "1";
                String previous = geneFolds.putIfAbsent(gene,fold);
                if (previous != null && !previous.equals(fold)) throw new IOException("Gene occurs in multiple held-out folds: "+gene);
                double alpha = number(row,columns.get("alpha"));
                if (!(alpha > 0 && alpha < 1)) throw new IOException("Alpha must be strictly between zero and one.");
                Level level = levels.computeIfAbsent(alpha,k -> new Level());
                int ci = cellIds.computeIfAbsent(cell,k -> cellIds.size());
                BitSet pairs = level.pairs.computeIfAbsent(gene,k -> new BitSet());
                if (pairs.get(ci)) throw new IOException("Duplicate cell/gene/alpha key: "+cell+", "+gene+", "+alpha);
                pairs.set(ci);
                double obs = number(row,columns.get("observed")), pred = number(row,columns.get("predicted"));
                double uncertainty = number(row,columns.get("uncertainty"));
                double low = number(row,columns.get("lower")), high = number(row,columns.get("upper"));
                if (low > high) throw new IOException("Reversed interval on record "+row.getRecordNumber());
                // NumPy's source mask tests != 0, which admits NaN. A comparison against NaN returns false.
                boolean use = obs != 0 && pred != 0 && uncertainty != 0;
                boolean inside = low < obs && obs < high, missing = Double.isNaN(low) || Double.isNaN(high);
                incomplete |= missing || !Double.isFinite(obs) || !Double.isFinite(pred) || !Double.isFinite(uncertainty);
                double width = high - low;
                level.all.add(use,inside,missing,width);
                level.folds.computeIfAbsent(fold,k -> new Counts()).add(use,inside,missing,width);
                level.genes.computeIfAbsent(gene,k -> new Counts()).add(use,inside,missing,width);
                level.cells.computeIfAbsent(cell,k -> new Counts()).add(use,inside,missing,width);
            }
        }
        if (levels.isEmpty()) throw new IOException("No interval records.");
        var first = levels.firstEntry().getValue().pairs;
        for (var level : levels.values())
            if (!level.pairs.equals(first)) throw new IOException("Cell/gene keys differ between alphas. Supply all interval rows, retaining missing bounds.");
        if (incomplete) warnings.add("Missing values occur. The original nonzero mask admits NaN. Missing endpoints count as misses for eligible rows; inspect missing_bounds and finite_widths.");
        if (levels.size() == 1) warnings.add("One alpha gives the original trapezoid area zero. Supply two or more alphas to assess calibration across levels.");
        var sizes = new HashMap<String,Integer>();
        for (String fold : geneFolds.values()) sizes.merge(fold,1,Integer::sum);
        var curves = new LinkedHashMap<Stratum,List<Double>>();
        try (var out = VariantScoreAnalysis.output(work,"coverage.tsv","alpha","nominal","stratum","id","rows","eligible","covered","coverage","missing_bounds","finite_widths","mean_finite_width")) {
            for (var entry : levels.entrySet()) {
                double alpha = entry.getKey(); Level level = entry.getValue();
                double weighted = 0;
                for (var fold : level.folds.entrySet()) weighted += sizes.get(fold.getKey()) * fold.getValue().coverage();
                // Every fold contributes its number of held-out genes, including a fold with undefined coverage.
                emit(out,curves,alpha,"overall","fold_weighted",level.all,weighted/geneFolds.size());
                emit(out,curves,alpha,"overall","pooled",level.all,level.all.coverage());
                for (String group : List.of("fold","gene","cell")) {
                    Map<String,Counts> byId = switch (group) { case "fold" -> level.folds; case "gene" -> level.genes; default -> level.cells; };
                    for (var groupEntry : new TreeMap<>(byId).entrySet())
                        emit(out,curves,alpha,group,groupEntry.getKey(),groupEntry.getValue(),groupEntry.getValue().coverage());
                }
            }
        }
        try (var out = VariantScoreAnalysis.output(work,"calibration-error.tsv","stratum","id","alpha_levels","defined_levels","absolute_error_area")) {
            var alphas = List.copyOf(levels.keySet());
            double geneArea = 0; int definedGenes = 0;
            for (var entry : curves.entrySet()) {
                var curve = entry.getValue(); double area = 0;
                int defined = 0;
                for (int i=0; i<alphas.size(); i++) {
                    if (Double.isFinite(curve.get(i))) defined++;
                    if (i == 0) continue;
                    double a = alphas.get(i-1), b = alphas.get(i);
                    area += (b-a)*(Math.abs(curve.get(i-1)-(1-a))+Math.abs(curve.get(i)-(1-b)))/2;
                }
                Stratum key = entry.getKey();
                out.printRecord(key.kind,key.id,curve.size(),defined,fmt(area));
                if (key.kind.equals("gene") && Double.isFinite(area)) { geneArea += area; definedGenes++; }
            }
            out.printRecord("gene_mean","all",levels.size(),"NA",fmt(geneArea/definedGenes));
        }
        manifest.put("alphas", List.copyOf(levels.keySet()));
        manifest.put("heldout_genes", geneFolds.size());
        manifest.put("cells", cellIds.size());
        manifest.put("folds", sizes.size());
    }

    private static void emit(VariantScoreAnalysis.TableWriter out, Map<Stratum,List<Double>> curves, double alpha, String kind,
                             String id, Counts counts, double coverage) throws IOException {
        curves.computeIfAbsent(new Stratum(kind,id),k -> new ArrayList<>()).add(coverage);
        out.printRecord(alpha,1-alpha,kind,id,counts.rows,counts.eligible,counts.covered,fmt(coverage),
                counts.missingBounds,counts.finiteWidths,fmt(counts.widthSum/counts.finiteWidths));
    }

    private static String id(CSVRecord row, int column) throws IOException {
        String id = row.get(column);
        if (id.isBlank() || id.indexOf('\t')>=0 || id.indexOf('\n')>=0 || id.indexOf('\r')>=0)
            throw new IOException("Blank or multiline identifier on interval record "+row.getRecordNumber());
        return id;
    }

    private static double number(CSVRecord row, int column) throws IOException {
        String s = row.get(column);
        if (s.isBlank() || s.equals("NA") || s.equals("NaN") || s.equals(".")) return Double.NaN;
        if (s.equals("inf") || s.equals("+inf")) return Double.POSITIVE_INFINITY;
        if (s.equals("-inf")) return Double.NEGATIVE_INFINITY;
        try { return Double.parseDouble(s); }
        catch (NumberFormatException ex) {throw new IOException("Invalid interval number on record "+row.getRecordNumber()+": "+s,ex);}
    }

    private static String fmt(double x) { return Double.isNaN(x) ? "NA" : Double.toString(x); }
}
