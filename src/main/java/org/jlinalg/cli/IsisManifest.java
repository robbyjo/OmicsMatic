/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMSequenceRecord;
import java.io.*;
import java.nio.file.Path;
import java.util.*;

/** MiSeq custom amplicon manifests for human nuclear chromosomes. */
final class IsisManifest {
    private IsisManifest() {}

    // UCSC goldenPath/{build}/bigZips/{build}.chrom.sizes in canonical numeric, X, Y order.
    private static final int[] HG19={
            249250621,243199373,198022430,191154276,180915260,171115067,159138663,146364022,
            141213431,135534747,135006516,133851895,115169878,107349540,102531392,90354753,
            81195210,78077248,59128983,63025520,48129895,51304566,155270560,59373566};
    private static final int[] HG38={
            248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,
            138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,
            83257441,80373285,58617616,64444167,46709983,50818468,156040895,57227415};

    static SAMFileHeader header(String build) throws IOException {
        int[] lengths=switch (build) {
            case "hg19" -> HG19;
            case "hg38" -> HG38;
            default -> throw new IOException("Choose hg19 or hg38 for the supplied human manifest");
        };
        var h=new SAMFileHeader();
        for (int n=0;n<lengths.length;n++) {
            var s=new SAMSequenceRecord("chr"+(n<22 ? Integer.toString(n+1) : n==22 ? "X" : "Y"),lengths[n]);
            s.setAssembly(build);
            h.addSequence(s);
        }
        h.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        h.createProgramRecord().setProgramName("OmicsMatic human panel alignment");
        h.addComment("Independent research comparison. Mapping quality unavailable. Check WARNINGS.md.");
        return h;
    }

    static String rc(String s) {
        var b=new StringBuilder(s.length());
        for (int k=s.length()-1;k>=0;k--) b.append(switch(s.charAt(k)) {
            case 'A' -> 'T';
            case 'C' -> 'G';
            case 'G' -> 'C';
            case 'T' -> 'A';
            case 'N' -> 'N';
            default -> throw new IllegalArgumentException("Noncanonical base");
        });
        return b.toString();
    }

    private record Probe(String ulso, String dlso) {}

    record Target(int row, String a, String b, int number, String chrom, int start, String forward,
                  boolean reverseR1, String r1, String r2) {
        boolean reverse(int mate) { return mate==1 ? reverseR1 : !reverseR1; }
        String leader(int mate) { return mate==1 ? r1 : r2; }
    }

    private static String value(Map<String,String> fields, String name) throws IOException {
        String v=fields.get(name);
        if (v==null || v.isBlank() || !v.equals(v.strip()) || v.chars().anyMatch(Character::isISOControl))
            throw new IOException("Missing or malformed manifest field " + name);
        return v;
    }

    private static String bases(Map<String,String> fields, String name) throws IOException {
        String v=value(fields,name).toUpperCase(Locale.ROOT);
        if (v.length()>4096 || !v.matches("[ACGT]+")) throw new IOException("Check A/C/G/T bases in " + name);
        return v;
    }

    static List<Target> read(Path path, String build, String layout, SAMFileHeader header) throws IOException {
        if (!Set.of("read1","read2").contains(layout)) throw new IOException("Set --layout read1 or read2");
        var probes=new HashMap<String,Probe>();
        var targets=new ArrayList<Target>();
        var keys=new HashSet<List<String>>();
        String section="";
        String[] names=null;
        try (var reader=FollowupSupport.textReader(path)) {
            int lineNo=0;
            for (String line;(line=reader.readLine())!=null;) {
                lineNo++;
                if (lineNo==1 && line.startsWith("\uFEFF")) line=line.substring(1);
                if (line.isBlank()) continue;
                String[] row=line.split("\t",-1);
                if (row[0].startsWith("[")) {
                    section=row[0];
                    if (!Set.of("[Header]","[Probes]","[Targets]").contains(section))
                        throw new IOException("Unsupported manifest section at line "+lineNo);
                    names=null;
                    continue;
                }
                if (section.equals("[Header]")) continue;
                if (section.isEmpty()) throw new IOException("Expected a tab-separated Illumina manifest");
                if (names==null) { names=row; continue; }
                Map<String,String> fields=new HashMap<>();
                for (int j=0;j<names.length;j++) {
                    if (!names[j].isBlank() && fields.put(names[j], j<row.length ? row[j] : "")!=null)
                        throw new IOException("Duplicate manifest column "+names[j]);
                }
                if (fields.containsKey("Build ID") && !value(fields,"Build ID").equals(build))
                    throw new IOException("Manifest Build ID differs from --build at line "+lineNo);
                if (fields.containsKey("Species") && !value(fields,"Species").equalsIgnoreCase("Homo sapiens"))
                    throw new IOException("Supply a human cancer panel manifest");
                if (section.equals("[Probes]")) {
                    var probe=new Probe(bases(fields,"ULSO Sequence"),bases(fields,"DLSO Sequence"));
                    if (probes.put(value(fields,"Target ID"),probe)!=null)
                        throw new IOException("Repeated Target ID at line "+lineNo);
                    continue;
                }
                String a=value(fields,"TargetA"), b=value(fields,"TargetB");
                if (!probes.containsKey(a) || !probes.containsKey(b))
                    throw new IOException("Unknown probe at line "+lineNo);
                int number=AnalysisFileSupport.positive(value(fields,"Target Number"),"Target Number");
                if (!keys.add(List.of(a,b,Integer.toString(number))))
                    throw new IOException("Repeated target row key at line "+lineNo);
                String chr=value(fields,"Chromosome");
                int start=AnalysisFileSupport.positive(value(fields,"Start Position"),"Start Position");
                int end=AnalysisFileSupport.positive(value(fields,"End Position"),"End Position");
                String strand=value(fields,"Probe Strand"), seq=bases(fields,"Sequence");
                String r1=rc(probes.get(b).dlso()),r2=probes.get(a).ulso();
                if (!Set.of("+","-").contains(strand) || header.getSequence(chr)==null
                        || end>header.getSequence(chr).getSequenceLength()
                        || end-start+1!=r1.length()+seq.length()+r2.length())
                    throw new IOException("Check canonical chr name, strand and inclusive probe span at line "+lineNo);
                boolean negative=strand.equals("-");
                boolean reverseR1=layout.equals("read1") ? negative : !negative;
                int pos=start+(reverseR1 ? r2.length() : r1.length());
                targets.add(new Target(targets.size()+1,a,b,number,chr,pos,negative ? rc(seq) : seq,reverseR1,r1,r2));
            }
        }
        if (targets.isEmpty()) throw new IOException("No human panel targets");
        return targets;
    }
}
