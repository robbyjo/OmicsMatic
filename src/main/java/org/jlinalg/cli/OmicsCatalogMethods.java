/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** Named methods within a particular paper observation. These are not extra software labels. */
final class OmicsCatalogMethods {
    private static final String RESOURCE_SNAPSHOT = "20261225-r16";
    static final List<String> SNAPSHOTS = List.of("20261226-r2", "20261226", RESOURCE_SNAPSHOT);
    static final String COLUMNS = "observation_row paper_id tool_id method aliases kind reported_version"
            + " use_in_paper command limits guide xml_url body_paragraph paragraph_sha256";
    private static final String PAPERS = "b30b6e725f13e40187c88a3777b949e986743ae7884909a284f741a1ea2b8e52";
    private static final String USES = "4702dbb1dc405dafd3bd380754a8c1840666759258beca3128fb0c4add452a4f";

    private OmicsCatalogMethods() {}

    static boolean available(String source, String snapshot) {
        return source == null && SNAPSHOTS.contains(snapshot);
    }

    static Map<Integer,List<CSVRecord>> load(String source, String snapshot, Map<String,CSVRecord> papers,
                                              List<CSVRecord> uses, Map<String,Object> manifest) throws Exception {
        if (!available(source,snapshot)) return Map.of();
        if (!PAPERS.equals(manifest.get("papers_tsv_sha256")) || !USES.equals(manifest.get("tool-uses_tsv_sha256")))
            throw new IllegalArgumentException("The packaged method index requires the original " + RESOURCE_SNAPSHOT + " paper and observation tables");
        // A status-only catalog update reuses the same observation rows, checked above.
        var rows = OmicsCatalogCli.read(null,RESOURCE_SNAPSHOT,"methods.tsv",COLUMNS,manifest);
        manifest.put("method_index_snapshot",RESOURCE_SNAPSHOT);
        var grouped = new HashMap<Integer,List<CSVRecord>>();
        for (var row : rows) {
            int index = Integer.parseInt(row.get("observation_row"));
            if (index < 1 || index > uses.size()) throw invalid(row);
            var use = uses.get(index - 1);
            var paper = papers.get(row.get("paper_id"));
            if (paper == null || !row.get("paper_id").equals(use.get("paper_id"))
                    || !row.get("tool_id").equals(use.get("tool_id"))
                    || !row.get("xml_url").startsWith("https://pmc-oa-opendata.s3.amazonaws.com/" + paper.get("pmcid") + ".")
                    || !row.get("body_paragraph").matches("[0-9]+")
                    || !row.get("paragraph_sha256").matches("[0-9a-f]{64}")) throw invalid(row);
            for (String field : List.of("kind","method","use_in_paper","command","limits","guide"))
                if (row.get(field).isBlank()) throw invalid(row);
            var group = grouped.computeIfAbsent(index,k -> new ArrayList<>());
            if (group.stream().anyMatch(r -> r.get("method").equalsIgnoreCase(row.get("method"))))
                throw invalid(row);
            group.add(row);
        }
        return grouped;
    }

    private static IllegalArgumentException invalid(CSVRecord row) {
        return new IllegalArgumentException("Check the link to the catalog in methods.tsv row " + row.getRecordNumber());
    }

    static List<CSVRecord> select(List<CSVRecord> rows, String method) {
        if (method == null || rows.isEmpty()) return rows;
        return rows.stream().filter(r -> r.get("method").equalsIgnoreCase(method)
                || Arrays.stream(r.get("aliases").split("[|]")).anyMatch(method::equalsIgnoreCase)).toList();
    }

    static boolean contains(List<CSVRecord> rows, String text) {
        for (var row : rows) {
            if (row.get("method").toLowerCase(Locale.ROOT).contains(text)) return true;
            for (String alias : row.get("aliases").split("[|]"))
                if (alias.toLowerCase(Locale.ROOT).contains(text)) return true;
        }
        return false;
    }
}
