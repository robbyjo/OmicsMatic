/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Read the common popscle demuxlet / freemuxlet droplet table and preserve upstream calls. */
final class PopscleTables {
    private PopscleTables() {}
    record Calls(int singlets,int doublets,int ambiguous,int negativeConfidence,Set<String> barcodes) {}
    static Set<String> names(Path input) throws IOException {
        Set<String> names=new LinkedHashSet<>();
        try(var in=IbdSegments.reader(input)) {
            for(String s;(s=in.readLine())!=null;) {
                if(s.isBlank() || s.chars().anyMatch(Character::isWhitespace) || !names.add(s))
                    throw new IOException("Expected unique identifiers, one per line in "+input);
            }
        }
        if(names.isEmpty()) throw new IOException("Empty identifier list: "+input);
        return names;
    }
    static Set<String> eligible(Path table,int minimum) throws IOException {
        Set<String> seen=new HashSet<>(), passed=new LinkedHashSet<>();
        try(var in=IbdSegments.reader(table)) {
            if(!"barcode\trna_umis".equals(in.readLine())) throw new IOException("Expected barcode and rna_umis TSV columns");
            for(String line;(line=in.readLine())!=null;) {
                String[] r=line.split("\t",-1);
                if(r.length!=2 || r[0].isBlank() || r[0].chars().anyMatch(Character::isWhitespace) || !seen.add(r[0]))
                    throw new IOException("Invalid or duplicate expression barcode");
                long count=Long.parseLong(r[1]);
                if(count<0) throw new IOException("Negative RNA UMI count for "+r[0]);
                if(count>=minimum) passed.add(r[0]);
            }
        }
        if(passed.isEmpty()) throw new IOException("No barcodes pass the expression UMI threshold");
        return passed;
    }
    static Calls singlets(Path input,Path output,Set<String> eligible,Set<String> candidates) throws IOException {
        Set<String> cells=new HashSet<>();
        int singlets=0,doublets=0,ambiguous=0,negative=0;
        try(var in=IbdSegments.reader(input);var out=Files.newBufferedWriter(output)) {
            String head=in.readLine();
            if(head==null) throw new IOException("Missing droplet table");
            List<String> h=Arrays.asList(head.split("\t",-1));
            int barcode=h.indexOf("BARCODE"), type=h.indexOf("DROPLET.TYPE"), donor=h.indexOf("SNG.BEST.GUESS");
            int snps=h.indexOf("NUM.SNPS"), reads=h.indexOf("NUM.READS");
            int llk=h.indexOf("BEST.LLK"), best=h.indexOf("BEST.POSTERIOR"), sng=h.indexOf("SNG.POSTERIOR");
            if(Collections.min(List.of(barcode,type,donor,snps,reads,llk,best,sng))<0 || new HashSet<>(h).size()!=h.size())
                throw new IOException("Expected the popscle droplet classification table");
            out.write("barcode\tdonor_or_cluster\n");
            for(String line;(line=in.readLine())!=null;) {
                String[] r=line.split("\t",-1);
                if(r.length!=h.size() || r[barcode].isBlank() || !cells.add(r[barcode]) || eligible!=null && !eligible.contains(r[barcode]))
                    throw new IOException("Unexpected or duplicated droplet row");
                if(Integer.parseInt(r[snps])<0 || Long.parseLong(r[reads])<0) throw new IOException("Invalid read or SNP count");
                try {
                    double likelihood=Double.parseDouble(r[llk]),confidence=Double.parseDouble(r[best]),probability=Double.parseDouble(r[sng]);
                    if(!Double.isFinite(likelihood) || likelihood<=-1e299 || !Double.isFinite(confidence) ||
                       !Double.isFinite(probability) || probability<0 || probability>1) throw new NumberFormatException();
                    if(confidence<0) negative++;
                } catch(NumberFormatException ex) {
                    throw new IOException("Unusable likelihood or posterior for "+r[barcode]+". Check missing or zero-sum donor genotype probabilities at retained sites.");
                }
                switch(r[type]) {
                    case "SNG" -> {
                        if(r[donor].isBlank() || candidates!=null && !candidates.contains(r[donor]))
                            throw new IOException("Singlet donor or cluster differs from candidates: "+r[donor]);
                        out.write(r[barcode]+"\t"+r[donor]+"\n"); singlets++;
                    }
                    case "DBL" -> doublets++;
                    case "AMB" -> ambiguous++;
                    default -> throw new IOException("Unknown upstream droplet type: "+r[type]);
                }
            }
        }
        return new Calls(singlets,doublets,ambiguous,negative,cells);
    }
    static long rows(Path path,String headerPrefix) throws IOException {
        try(var in=IbdSegments.reader(path)) {
            String header=in.readLine();
            if(header==null || !header.startsWith(headerPrefix)) throw new IOException("Unexpected header in "+path.getFileName());
            long n=0;
            while(in.readLine()!=null) n++;
            return n;
        }
    }
}
