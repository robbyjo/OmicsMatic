/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** The mode-1 alignment payload. The trainer's suffix array is a temporary input. */
final class BwaMemeIndex {
    private BwaMemeIndex() {}
    static final String REF="ref.fa";
    static final String SA=REF+".suffixarray_uint64";
    static final List<String> FILES=List.of(REF,REF+".amb",REF+".ann",REF+".pac",REF+".0123",
            REF+".pos_packed",SA+"_L0_PARAMETERS",SA+"_L1_PARAMETERS",SA+"_L2_PARAMETERS");
    private static final String HEADER="BWA-MEME\t1.0.4\tmode1\t";

    static void save(Path dir,Path dest,String runtimeHash) throws IOException {
        StringBuilder table=new StringBuilder(HEADER).append(runtimeHash).append('\n');
        for (String name:FILES) {
            Path file=dir.resolve(name);
            if (!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS) || Files.size(file)==0)
                throw new IOException("Incomplete learned index at "+name+". Inspect index.log and train.log");
            table.append(name).append('\t').append(Files.size(file)).append('\t')
                    .append(FollowupSupport.hash(file)).append('\n');
        }
        for (String name:FILES) Files.move(dir.resolve(name),dest.resolve(name));
        Files.writeString(dest.resolve("index.tsv"),table.toString(),StandardOpenOption.CREATE_NEW);
    }

    static Path load(Path source,MouseMappingRun job,String runtimeHash) throws IOException {
        Path root=source.toAbsolutePath().normalize();
        var receipt=job.track("index",root.resolve("index.tsv"));
        var rows=Files.readAllLines(receipt.path());
        if (rows.size()!=FILES.size()+1 || !rows.get(0).equals(HEADER+runtimeHash))
            throw new IOException("Incompatible index. Restore the original runtime or rebuild with mouse-mapping index");
        int i=0;
        for (String name:FILES) {
            Path p=root.resolve(name);
            if (Files.isSymbolicLink(p)) throw new IOException("Index symlink disallowed for "+name);
            var pin=job.track("index/"+name,p);
            if (!rows.get(++i).equals(name+"\t"+Files.size(p)+"\t"+pin.sha256()))
                throw new IOException("Changed index file "+name+". Restore or rebuild the complete index");
        }
        return root.resolve(REF);
    }
}
