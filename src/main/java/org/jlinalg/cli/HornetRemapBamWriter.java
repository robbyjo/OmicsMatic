/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.BAMFileWriter;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMTextHeaderCodec;
import java.io.StringWriter;
import java.nio.file.Path;

/** Preserve the input header version while emitting original records in Hornet's encounter order. */
final class HornetRemapBamWriter extends BAMFileWriter {
    private final String originalHeader;

    HornetRemapBamWriter(Path destination,SAMFileHeader header) {
        super(destination.toFile());
        var text=new StringWriter();
        new SAMTextHeaderCodec().encode(text,header,true);
        originalHeader=text.toString();
        setSortOrder(header.getSortOrder(),true);
        setHeader(header.clone());
        setSortOrderChecking(false);
    }

    @Override protected void writeHeader(SAMFileHeader header) {
        super.writeHeader(originalHeader);
    }
}
