/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** Disambiguate qpDstat's low-information zero placeholders when the user suppresses SNP counts. */
final class AdmixToolsSnpAudit {
    private AdmixToolsSnpAudit() {}

    static Map<List<String>,List<String>> ambiguous(Path report,boolean printSd) throws IOException {
        var zeros=new LinkedHashMap<List<String>,List<String>>();
        try(var lines=Files.newBufferedReader(report,StandardCharsets.ISO_8859_1)) {
            for(String raw;(raw=lines.readLine())!=null;) {
                String line=raw.strip();
                if(!line.startsWith("result:"))continue;
                var fields=List.of(line.substring(7).strip().split("\\s+"));
                int z=printSd?6:5;
                if(fields.size()!=z+1)throw new IOException("Unexpected qpDstat result with SNP counts suppressed");
                // Nonfinite values are handled by the ordinary report verifier. The source prints fixed decimals.
                if(fields.get(4).matches("[-+]?0(?:\\.0+)?") && fields.get(z).matches("[-+]?0(?:\\.0+)?"))
                    zeros.putIfAbsent(List.copyOf(fields.subList(0,4)),List.copyOf(fields));
            }
        }
        return zeros;
    }

    static Map<List<String>,Long> readCounts(Path log,Map<List<String>,List<String>> requested) throws IOException {
        var counts=new LinkedHashMap<List<String>,Long>();
        boolean complete=false;
        try(var lines=Files.newBufferedReader(log,StandardCharsets.ISO_8859_1)) {
            for(String raw;(raw=lines.readLine())!=null;) {
                String line=raw.strip();
                if(line.startsWith("##end of qpDstat") || line.startsWith("## end of qpDstat"))complete=true;
                if(!line.startsWith("result:"))continue;
                var fields=List.of(line.substring(7).strip().split("\\s+"));
                if(fields.size()<9)throw new IOException("Truncated qpDstat SNP-count verification row");
                var key=List.copyOf(fields.subList(0,4));
                if(!fields.subList(0,fields.size()-3).equals(requested.get(key)))
                    throw new IOException("Original count-verification statistics disagree for quartet "+String.join(" ",key));
                long sites;
                try {sites=Long.parseLong(fields.get(fields.size()-1));}
                catch(NumberFormatException e){throw new IOException("Invalid qpDstat verification SNP count",e);}
                if(sites<0 || counts.putIfAbsent(key,sites)!=null)throw new IOException("Invalid or duplicate quartet in SNP-count verification");
            }
        }
        if(!complete || !counts.keySet().equals(requested.keySet()))throw new IOException("Incomplete qpDstat SNP-count verification");
        return counts;
    }
}
