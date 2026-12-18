/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Match the two P032 SDRFs by raw filename, never by row or file sort order. */
final class HumanPsmDesign {
    private HumanPsmDesign() {}
    private static final List<String> REQUIRED=List.of("characteristics[organism]",
            "characteristics[phenotype]","characteristics[biological replicate]",
            "comment[data file]","factor value[phenotype]");

    static Map<String,List<String>> read(Path file) throws IOException {
        Map<String,List<String>> layout=new TreeMap<>();
        Set<String> observed=new HashSet<>();
        try (var reader=FollowupSupport.textReader(file)) {
            String line=reader.readLine();
            if (line==null) throw new IOException("Missing SDRF header");
            String[] fields=line.split("\t",-1);
            int[] idx=new int[REQUIRED.size()];
            // The community SDRF repeats an unrelated sdrf template column.
            for (int i=0;i<idx.length;i++) {
                String label=REQUIRED.get(i);
                int pos=Arrays.asList(fields).indexOf(label);
                if (pos<0 || Arrays.asList(fields).lastIndexOf(label)!=pos)
                    throw new IOException("Supply exactly one SDRF column "+label);
                idx[i]=pos;
            }
            int n=1;
            while ((line=reader.readLine())!=null) {
                n++;
                var row=line.split("\t",-1);
                if (row.length!=fields.length || line.indexOf('\ufffd')>=0)
                    throw new IOException("Check the SDRF fields at line "+n);
                String state=row[idx[1]], rep=row[idx[2]], raw=row[idx[3]], bait=row[idx[4]];
                if (!row[idx[0]].equals("Homo sapiens") || !Set.of("resting","stimulated").contains(state)
                        || !Set.of("IgG IP","MED12 IP").contains(bait) || !rep.matches("[123]")
                        || !raw.matches("lu[0-9]+\\.raw"))
                    throw new IOException("Invalid P032 sample assignment at SDRF line "+n);
                String name=raw.substring(0,raw.length()-4);
                List<String> runs=layout.computeIfAbsent(state+"/"+bait,
                        key->new ArrayList<>(Collections.nCopies(3,null)));
                if (!observed.add(name) || runs.set(Integer.parseInt(rep)-1,name)!=null)
                    throw new IOException("Repeated filename or replicate at SDRF line "+n);
            }
        }
        if (observed.size()!=12) throw new IOException("Supply all 12 P032 state, pulldown and replicate assignments");
        return layout;
    }

    static Map<String,List<String>> verify(Path design,Path check) throws IOException {
        if (Files.isSameFile(design,check))
            throw new IOException("Supply the two distinct original SDRF files");
        var layout=read(design);
        if (!layout.equals(read(check)))
            throw new IOException("SDRF assignments disagree. Check state, pulldown, replicate and raw file");
        return layout;
    }

    static Path report(Path dir,String run) throws IOException {
        String base="interact-"+run+".pep.xml";
        Path plain=dir.resolve(base),gz=dir.resolve(base+".gz");
        boolean a=Files.exists(plain),b=Files.exists(gz);
        if (a && b) throw new IOException("Choose one compressed or plain report for "+run);
        if (!a && !b) throw new NoSuchFileException("Restore "+base+" or its .gz file");
        return a?plain:gz;
    }
}
