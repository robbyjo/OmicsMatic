/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** Count biological samples independently and complete their observed cell-group axis. */
final class SccompPrepare {
    private static final class Sample {
        final Map<String,Long> counts = new HashMap<>();
        final List<String> covariates;
        long total;
        Sample(List<String> covariates) { this.covariates = covariates; }
    }

    static void run(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        boolean cells = options.containsKey("cells");
        if (cells == options.containsKey("counts"))
            throw new IOException("Supply one input, --cells for one row per cell or --counts for sample-by-group counts");
        String sampleColumn = options.getOrDefault("sample-column","sample");
        String groupColumn = options.getOrDefault("group-column","cell_group");
        String countColumn = options.getOrDefault("count-column","count");
        String cellId = options.get("cell-column");
        if ((cellId != null && !cells) || (cells && options.containsKey("count-column")))
            throw new IOException("Use --cell-column with cell-level input and --count-column with aggregated input");
        List<String> covariates = options.containsKey("covariates")
                ? Arrays.stream(options.get("covariates").split(",",-1)).map(String::strip).toList() : List.of();
        var columns = new ArrayList<>(List.of(sampleColumn,groupColumn));
        if (!cells) columns.add(countColumn);
        if (cellId != null) columns.add(cellId);
        columns.addAll(covariates);
        if (new HashSet<>(columns).size() != columns.size() || columns.stream().anyMatch(String::isBlank)
                || covariates.stream().anyMatch(Set.of("sample","cell_group","count","exposure")::contains))
            throw new IOException("Choose distinct, nonempty input columns and unique covariate names");
        var samples = new TreeMap<String,Sample>(SccompCli.LABEL_ORDER);
        var groups = new TreeSet<String>(SccompCli.LABEL_ORDER);
        record Cell(String sample, String id) {}
        var ids = cellId == null ? null : new HashSet<Cell>();
        long rows = 0;
        try (var input = new NumbatTable(ExpansionHunterCli.input(options,cells?"cells":"counts",manifest),
                columns.toArray(String[]::new))) {
            for (CSVRecord row; (row=input.next())!=null;) {
                String sample = SccompCli.label(row,sampleColumn);
                String group = SccompCli.label(row,groupColumn);
                var values = new ArrayList<String>();
                for (String name : covariates) values.add(SccompCli.label(row,name));
                Sample s = samples.computeIfAbsent(sample,k -> new Sample(values));
                if (!s.covariates.equals(values)) throw new IOException("Covariates differ within sample " + sample);
                if (ids != null && !ids.add(new Cell(sample,SccompCli.label(row,cellId))))
                    throw new IOException("Duplicate cell identifier within sample at row " + row.getRecordNumber());
                long count = cells ? 1 : NumbatTable.count(row,countColumn);
                if (cells) s.counts.merge(group,1L,Math::addExact);
                else if (s.counts.putIfAbsent(group,count) != null)
                    throw new IOException("Duplicate sample and cell-group count at row " + row.getRecordNumber());
                s.total = Math.addExact(s.total,count);
                if (s.total > Integer.MAX_VALUE) throw new IOException("Sample total exceeds the Stan integer range");
                groups.add(group);
                rows++;
            }
        }
        if (rows == 0) throw new IOException("No observations were supplied");
        var countHeader = new ArrayList<>(List.of("sample","cell_group","count"));
        countHeader.addAll(covariates);
        var sampleHeader = new ArrayList<>(List.of("sample","exposure"));
        sampleHeader.addAll(covariates);
        long filled = 0, empty = 0;
        try (var counts = VariantScoreAnalysis.output(work,"counts.tsv",countHeader.toArray(String[]::new));
             var totals = VariantScoreAnalysis.output(work,"samples.tsv",sampleHeader.toArray(String[]::new))) {
            for (var entry : samples.entrySet()) {
                Sample s = entry.getValue();
                var sampleRow = new ArrayList<Object>(List.of(entry.getKey(),s.total));
                sampleRow.addAll(s.covariates);
                totals.printRecord(sampleRow.toArray());
                if (s.total == 0) empty++;
                for (String group : groups) {
                    if (!s.counts.containsKey(group)) filled++;
                    var fields = new ArrayList<Object>(List.of(entry.getKey(),group,s.counts.getOrDefault(group,0L)));
                    fields.addAll(s.covariates);
                    counts.printRecord(fields.toArray());
                }
            }
        }
        manifest.put("input_mode",cells?"cells":"counts");
        manifest.put("input_rows",rows); manifest.put("samples",samples.size()); manifest.put("cell_groups",groups.size());
        manifest.put("inserted_zero_pairs",filled); manifest.put("zero_exposure_samples",empty);
        if (filled > 0) warnings.add("Inserted count zero for " + filled
                + " unobserved sample and cell-group pairs. Verify these represent observed sampling zeros.");
        if (empty > 0) warnings.add(empty + " samples have zero exposure. Check their sampling and annotations before fitting.");
    }
}
