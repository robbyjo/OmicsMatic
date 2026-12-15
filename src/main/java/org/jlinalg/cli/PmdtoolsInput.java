/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Locale;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;

/** Supplies SAM text records in file order, preserving the original lines when the input is text. */
final class PmdtoolsInput {
    private PmdtoolsInput() {}

    @FunctionalInterface
    interface Line {
        void accept(String samLine) throws Exception;
    }

    static void read(Path input, Line sink) throws Exception {
        String name = input.getFileName().toString().toLowerCase(Locale.ROOT);
        if (name.endsWith(".cram"))
            throw new IOException("Convert the CRAM with its matching reference to MD-tagged SAM or BAM");
        if (!name.endsWith(".bam")) {
            try (var reader = GwasE2gTsv.open(input)) {
                for (String line; (line = reader.readLine()) != null;) sink.accept(line);
            }
            return;
        }
        var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT);
        try (var sam = factory.open(input.toFile())) {
            for (String line : sam.getFileHeader().getSAMString().lines().toList()) sink.accept(line);
            for (var record : sam) {
                String line = record.getSAMString();
                if (line.endsWith("\n")) line = line.substring(0, line.length() - 1);
                if (line.endsWith("\r")) line = line.substring(0, line.length() - 1);
                sink.accept(line);
            }
        }
    }
}
