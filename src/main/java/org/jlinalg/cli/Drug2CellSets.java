/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

final class Drug2CellSets {
    private Drug2CellSets() {}

    static Map<String,List<String>> read(Path path, String selection) throws IOException {
        Map<String,Map<String,List<String>>> categories = new LinkedHashMap<>();
        try (var input = MilopyTable.open(path)) {
            int setCol = input.column("set");
            int geneCol = input.column("gene");
            int categoryCol = input.header.indexOf("category");
            if (selection != null && categoryCol < 0) throw new IOException("--categories requires a category column in the target table");
            for (CSVRecord row; (row = input.next()) != null;) {
                String category = categoryCol < 0 ? "" : row.get(categoryCol);
                String set = row.get(setCol);
                String gene = row.get(geneCol);
                if (set.isEmpty() || gene.isEmpty() || (categoryCol >= 0 && category.isEmpty()))
                    throw new IOException("Empty target identifier at record " + row.getRecordNumber());
                categories.computeIfAbsent(category, k -> new LinkedHashMap<>())
                        .computeIfAbsent(set, k -> new ArrayList<>()).add(gene);
            }
        }
        if (categories.isEmpty()) throw new IOException("The target table has no gene sets");
        List<String> order = selection == null ? new ArrayList<>(categories.keySet()) :
                new ArrayList<>(new LinkedHashSet<>(Arrays.asList(selection.split(",", -1))));
        // ChainMap orders keys from the last category and takes the first matching definition.
        var result = new LinkedHashMap<String,List<String>>();
        for (int i = order.size() - 1; i >= 0; i--) {
            var groups = categories.get(order.get(i));
            if (groups == null) throw new IOException("Unknown target category '" + order.get(i) + "'");
            result.putAll(groups);
        }
        return result;
    }
}
