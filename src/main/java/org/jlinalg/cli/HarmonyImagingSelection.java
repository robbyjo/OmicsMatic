/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** Optional source-column and well filters applied to an existing measurement export. */
final class HarmonyImagingSelection {
    private record Well(String row,String col) {}
    private final int[] complete;
    private final int rangeColumn;
    private final BigDecimal lower,upper;
    private final boolean inclusive;
    private final Set<Well> excluded=new HashSet<>();
    private final int rowColumn,colColumn;
    private final String plane;
    private final int planeColumn;
    final Map<String,Long> exclusions=new LinkedHashMap<>();

    HarmonyImagingSelection(Map<String,String> options,List<String> header,Map<String,Object> manifest) throws IOException {
        String prefix=options.get("complete-prefix");
        if (prefix!=null && prefix.isEmpty()) throw new IOException("Provide a nonempty --complete-prefix");
        String list=options.get("complete-columns");
        if (list!=null && prefix!=null) throw new IOException("Use either --complete-columns or --complete-prefix");
        if (list==null) {
            complete=prefix==null ? new int[0] : IntStream.range(0,header.size()).filter(i->header.get(i).startsWith(prefix)).toArray();
        } else {
            Path file=Path.of(list);
            String sha=FollowupSupport.hash(file);
            var required=Files.readAllLines(file);
            if (required.isEmpty() || new HashSet<>(required).size()!=required.size() || required.stream().anyMatch(String::isBlank))
                throw new IOException("Supply each required measurement column once in --complete-columns");
            complete=new int[required.size()];
            for (int i=0;i<complete.length;i++) complete[i]=HarmonyImagingExport.index(header,required.get(i));
            if (!sha.equals(FollowupSupport.hash(file))) throw new IOException("Required columns changed during analysis");
            manifest.put("required_measurement_columns_sha256",sha);
            manifest.put("required_measurement_columns",complete.length);
        }
        plane=options.get("plane");
        planeColumn=plane==null ? -1 : HarmonyImagingExport.index(header,"Plane");
        if (plane!=null) manifest.put("selected_source_plane",plane);
        if (prefix!=null && complete.length==0) throw new IOException("No source columns begin with --complete-prefix "+prefix);
        String name=options.get("range-column");
        rangeColumn=name==null ? -1 : HarmonyImagingExport.index(header,name);
        lower=bound(options,"min");
        upper=bound(options,"max");
        if ((rangeColumn>=0)!=(lower!=null || upper!=null)) throw new IOException("Supply --range-column with --min or --max");
        if (lower!=null && upper!=null && lower.compareTo(upper)>0) throw new IOException("--min exceeds --max");
        String rule=options.getOrDefault("range-rule","closed");
        if (!Set.of("closed","open").contains(rule)) throw new IOException("Choose --range-rule closed or open");
        if (options.containsKey("range-rule") && rangeColumn<0) throw new IOException("--range-rule requires --range-column");
        inclusive=rule.equals("closed");
        String drop=options.get("exclude-wells");
        if (drop!=null) {
            Path file=Path.of(drop);
            rowColumn=HarmonyImagingExport.index(header,"Row");
            colColumn=HarmonyImagingExport.index(header,"Column");
            String hash=FollowupSupport.hash(file);
            try (var stream=Files.newBufferedReader(file);var tab=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(stream)) {
                if (!tab.getHeaderNames().containsAll(List.of("Row","Column"))) throw new IOException("--exclude-wells needs Row and Column headers");
                String plate=options.get("exclusion-plate");
                boolean hasPlate=tab.getHeaderNames().contains("plate");
                if (hasPlate!=(plate!=null)) throw new IOException("For a plate column in --exclude-wells supply its exact --exclusion-plate ID");
                boolean matched=false;
                for (var r:tab) {
                    if (hasPlate && !r.get("plate").equals(plate)) continue;
                    matched=true;
                    var well=new Well(r.get("Row"),r.get("Column"));
                    if (well.row().isBlank() || well.col().isBlank()) throw new IOException("Blank Row or Column in exclusion table");
                    excluded.add(well);
                }
                if (hasPlate && !matched) throw new IOException("No rows match --exclusion-plate "+plate);
                if (hasPlate) manifest.put("well_exclusion_plate",plate);
            }
            if (!hash.equals(FollowupSupport.hash(file))) throw new IOException("Well exclusions changed during review");
            manifest.put("exclude_wells_sha256",hash);
            manifest.put("distinct_wells_to_exclude",excluded.size());
        } else {
            if (options.containsKey("exclusion-plate")) throw new IOException("--exclusion-plate requires --exclude-wells");
            rowColumn=-1; colColumn=-1;
        }
        if (prefix!=null) {
            manifest.put("required_measurement_column_prefix",prefix);
            manifest.put("required_measurement_columns",complete.length);
        }
        if (rangeColumn>=0) {
            manifest.put("range_column",name);
            manifest.put("range_min",lower==null?"NA":lower.toPlainString());
            manifest.put("range_max",upper==null?"NA":upper.toPlainString());
            manifest.put("range_rule",rule);
        }
    }

    private static BigDecimal bound(Map<String,String> options,String key) throws IOException {
        String raw=options.get(key);
        if (raw==null) return null;
        var value=HarmonyImagingExport.numeric(raw,0,"--"+key);
        if (value==null) throw new IOException("--"+key+" requires a finite number");
        return value;
    }

    String exclusion(CSVRecord row) throws IOException {
        if (rowColumn>=0 && excluded.contains(new Well(row.get(rowColumn),row.get(colColumn)))) return "excluded_well";
        if (planeColumn>=0 && !plane.equals(row.get(planeColumn))) return "unselected_plane";
        for (int i:complete) if (HarmonyImagingExport.emptyValue(row.get(i).strip())) return "missing_required_measurement";
        if (rangeColumn>=0) {
            var x=HarmonyImagingExport.numeric(row.get(rangeColumn),row.getRecordNumber(),"range column");
            if (x==null) return "missing_range_measurement";
            if (lower!=null && (x.compareTo(lower)<0 || !inclusive && x.compareTo(lower)==0)) return "below_range";
            if (upper!=null && (x.compareTo(upper)>0 || !inclusive && x.compareTo(upper)==0)) return "above_range";
        }
        return null;
    }
}
