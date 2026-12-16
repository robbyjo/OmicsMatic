/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

final class CbioportalStudyInput {
    private CbioportalStudyInput() {}

    static String id(CSVRecord row, String column) throws IOException {
        String value = row.get(column);
        if (!row.isConsistent() || value.isBlank() || !value.equals(value.strip()))
            throw new IOException("Invalid "+column+" or field count at data row "+row.getRecordNumber());
        return value;
    }

    static Map<String,String> samplePatients(Path study) throws IOException {
        var samples = new LinkedHashMap<String,String>();
        try (var rows=IntogenTables.open(study.resolve("samples.tsv"),List.of("sample_id","patient_id"))) {
            for (var row:rows) {
                String sample=id(row,"sample_id");
                if (samples.putIfAbsent(sample,id(row,"patient_id"))!=null)
                    throw new IOException("Duplicate sample in samples.tsv: "+sample);
            }
        }
        if (samples.isEmpty()) throw new IOException("The study contains no samples");
        return samples;
    }

    static Set<String> selectedSamples(Map<String,String> samples, String file) throws IOException {
        if (file==null) return samples.keySet();
        var selected=new LinkedHashSet<String>();
        try (var rows=IntogenTables.open(Path.of(file),List.of("sample_id"))) {
            for (var row:rows) {
                String sample=id(row,"sample_id");
                if (!samples.containsKey(sample)) throw new IOException("Unknown selected sample: "+sample);
                if (!selected.add(sample)) throw new IOException("Duplicate selected sample: "+sample);
            }
        }
        return selected;
    }

    static boolean missing(String token) {
        return switch (token.strip().toUpperCase(Locale.ROOT)) {
            case "", "NA", "N/A", "NAN", "[NOT AVAILABLE]", "[NOT APPLICABLE]" -> true;
            default -> false;
        };
    }
}
