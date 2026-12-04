/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;

/** Input population used to cross-check the original FastQC report. */
record FastqcInput(Path file, String format, String key, String label, long count) {
    static FastqcInput alignment(Path path, String scope, Map<String, Object> session) throws IOException {
        if (!scope.equals("all") && !scope.equals("mapped")) {
            throw new IllegalArgumentException("--alignment-scope must be all or mapped");
        }
        Path file = path.toAbsolutePath().normalize();
        if (!Files.isRegularFile(file)) throw new IOException("Missing alignment input: " + file);
        long records = 0;
        long mapped = 0;
        String format;
        try (var reader = SamReaderFactory.makeDefault().open(file)) {
            if (reader.type() == SamReader.Type.SAM_TYPE) format = "sam";
            else if (reader.type() == SamReader.Type.BAM_TYPE) format = "bam";
            else throw new IOException("FastQC requires a SAM or BAM alignment");
            for (var record : reader) {
                records++;
                if (!record.getReadUnmappedFlag()) mapped++;
            }
        }
        session.put("alignment_population", Map.of("all_records", records, "mapped_records", mapped, "scope", scope));
        boolean mappedOnly = scope.equals("mapped");
        return new FastqcInput(file, mappedOnly ? format + "_mapped" : format, "alignment", "alignment", mappedOnly ? mapped : records);
    }
}
