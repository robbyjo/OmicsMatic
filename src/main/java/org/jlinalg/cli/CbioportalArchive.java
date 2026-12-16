/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.compress.archivers.tar.TarArchiveEntry;
import org.apache.commons.compress.archivers.tar.TarArchiveInputStream;

/** Read one expected regular file. Archive entry names never become filesystem paths. */
final class CbioportalArchive {
    private CbioportalArchive() {}
    static void extract(Path archive,String member,long expected,long budget,Path output) throws IOException {
        long expanded=0;
        long expansionLimit=budget>Long.MAX_VALUE/8 ? Long.MAX_VALUE : budget*8;
        try(var raw=Files.newInputStream(archive);
            var tar=new TarArchiveInputStream(new GZIPInputStream(new BufferedInputStream(raw)))) {
            TarArchiveEntry entry;
            while((entry=tar.getNextEntry())!=null) {
                long size=entry.getSize();
                if(size<0 || size>expansionLimit-expanded)
                    throw new IOException("Official study archive exceeds the bounded scan. Increase --max-bytes or restore the pinned source cache");
                expanded+=size;
                if(!entry.getName().equals(member)) continue;
                if(!entry.isFile() || entry.isSparse() || entry.isLink() || entry.isSymbolicLink() || size!=expected)
                    throw new VariantScoreAnalysis.Unavailable("Bulk archive lacks the expected regular file and exact size for "+member+". Restore the pinned source cache");
                try(var out=Files.newOutputStream(output)) {
                    if(tar.transferTo(out)!=expected) throw new IOException("Truncated study archive member "+member);
                }
                return;
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Bulk archive does not contain "+member+". Restore the pinned source cache");
    }
}
