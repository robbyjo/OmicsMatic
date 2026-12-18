/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.textReader;

/** Validate one FASTA assembly, preserve names and masking and write LF-terminated records. */
final class AssemblyFasta {
    private AssemblyFasta() {}

    private static void check(boolean ok,String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    static Map<String,Long> genome(Path fasta, Path copy) throws IOException {
        var lengths=new LinkedHashMap<String,Long>();
        var bases=Pattern.compile("[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+");
        var names=Pattern.compile("[A-Za-z0-9_][A-Za-z0-9_.:|+-]*");
        try (var in=textReader(fasta); var out=Files.newBufferedWriter(copy,StandardOpenOption.CREATE_NEW)) {
            String id=null;
            long n=0;
            for (String row;(row=in.readLine())!=null;) {
                n++;
                if (row.startsWith(">")) {
                    id=row.substring(1).split("\\s+",2)[0];
                    check(names.matcher(id).matches(),"Use simple distinct contig IDs after > on line "+n);
                    check(lengths.putIfAbsent(id,0L)==null,"Repeated FASTA ID "+id);
                } else {
                    check(id!=null && bases.matcher(row).matches(),"Expected IUPAC DNA on FASTA line "+n);
                    lengths.put(id,Math.addExact(lengths.get(id),row.length()));
                }
                out.write(row);
                out.write('\n');
            }
            check(!lengths.isEmpty() && !lengths.containsValue(0L),"Supply nonempty FASTA sequences");
        }
        return lengths;
    }
}
