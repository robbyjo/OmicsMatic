/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Human WGS TelSeq v0.0.2, using the R003 read length and cutoff by default. */
final class TelSeqCli {
    private TelSeqCli() {}
    private static final String UNKNOWN = "UNKNOWN";
    private static final String HELP = """
            telseq estimate --input human.bam --out NEW [--read-length 150] [--threshold 10]
                            [--grouping separate|merge|ignore] [--terminal-record upstream|once]
              Stream human SAM or BAM. Default reports each read group separately as in R003's tool.
              merge and ignore require a single sample. UNKNOWN means no usable length estimate.
              Upstream compatibility counts the last valid terminal alignment twice. Use once
              for one pass per record. Review WARNINGS.md and diagnostics.tsv before using results.
              SKIP3. Restore input. FAIL2. Check format, read groups, read length and threshold.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("estimate")) throw new IllegalArgumentException("Choose estimate");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","read-length","threshold","grouping","terminal-record","out"));
            return VariantScoreAnalysis.execute("telseq","estimate",opts,out,err,(dest,m,w) -> {
                Pin bam = input(opts,"input");
                int length = positive(opts.getOrDefault("read-length","150"),"read-length");
                int threshold = positive(opts.getOrDefault("threshold","10"),"threshold");
                if (length>100000 || threshold>length/6)
                    throw new IOException("Read length must be <=100000 and threshold <= floor(read-length/6)");
                String grouping=opts.getOrDefault("grouping","separate");
                if (!Set.of("separate","merge","ignore").contains(grouping))
                    throw new IOException("Choose separate, merge or ignore for --grouping");
                String terminal=opts.getOrDefault("terminal-record","upstream");
                if (!Set.of("upstream","once").contains(terminal))
                    throw new IOException("Choose upstream or once for --terminal-record");
                m.put("input_sha256",bam.sha256());
                m.put("read_length",length);
                m.put("threshold",threshold);
                m.put("grouping",grouping);
                m.put("terminal_record",terminal);
                var groups = new TreeMap<String,Counts>();
                long scanned=0, skipped=0, over=0;
                // Allow unmatched RG values so we can skip and report them like TelSeq.
                try (SamReader reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                        .open(bam.path().toFile())) {
                    if (reader.type()==SamReader.Type.CRAM_TYPE)
                        throw new IOException("Supply a SAM or BAM file instead of CRAM");
                    var header=reader.getFileHeader().getReadGroups();
                    var samples=new HashSet<String>();
                    for (var rg : header) {
                        String sample=Objects.requireNonNullElse(rg.getSample(),"");
                        samples.add(sample);
                        if (groups.put(rg.getId(),new Counts(sample,Objects.requireNonNullElse(rg.getLibrary(),UNKNOWN),length))!=null)
                            throw new IOException("Duplicate read group "+rg.getId());
                    }
                    if (!grouping.equals("separate") && samples.size()>1)
                        throw new IOException("Multiple samples. Keep --grouping separate to avoid mixing individuals");
                    boolean useTags=!header.isEmpty() && !grouping.equals("ignore");
                    if (!useTags) {
                        groups.clear();
                        groups.put(UNKNOWN,new Counts(UNKNOWN,grouping.equals("ignore")?"":UNKNOWN,length));
                        w.add("Read groups absent or ignored. Confirm the input contains a single individual.");
                    }
                    SAMRecord last=null;
                    Counts lastCounts=null;
                    for (SAMRecord record : reader) {
                        scanned++;
                        last=record;
                        String tag = useTags ? record.getStringAttribute("RG") : UNKNOWN;
                        lastCounts = tag==null ? null : groups.get(tag);
                        if (lastCounts==null) { skipped++; continue; }
                        if (!lastCounts.observe(record)) over++;
                    }
                    // v0.0.2 processes BamTools' alignment object once more on failed EOF read.
                    if (terminal.equals("upstream")) {
                        if (lastCounts!=null) {
                            lastCounts.observe(last);
                            w.add("TelSeq v0.0.2 counted the final alignment twice at EOF. Use --terminal-record once to count it once.");
                        } else if (last==null && !useTags) {
                            Counts empty=groups.get(UNKNOWN);
                            empty.total=empty.mapped=empty.tel[0]=1;
                            w.add("Empty ungrouped file. Upstream EOF adds one empty observation. No measured length is available.");
                        }
                    }
                }
                m.put("physical_records",scanned);
                m.put("missing_or_unrecognized_rg",skipped);
                m.put("above_motif_capacity",over);
                if (skipped>0) w.add("Skipped "+skipped+" records with missing or undeclared RG. Check header and read tags.");
                if (over>0) w.add("Excluded "+over+" reads above the configured motif capacity from both histograms. Check --read-length.");
                if (grouping.equals("merge") && groups.size()>1) {
                    String ids=String.join("|",groups.keySet());
                    Counts combined=merge(groups.values(),length);
                    groups.clear();
                    groups.put(ids,combined);
                    w.add("Merged counts use TelSeq's integer-weighted read-group averages. Use separate for unmerged totals.");
                }
                int valid=0;
                try (var results=output(dest,"estimates.tsv",columns(length));
                     var details=output(dest,"diagnostics.tsv","ReadGroup","telomeric_reads","normalizing_reads","status")) {
                    for (var entry : groups.entrySet()) {
                        String id=entry.getKey();
                        Counts c=entry.getValue();
                        long tel=0, gc=0;
                        float numerator=0, denominator=0;
                        for (int i=threshold; i<c.tel.length; i++) {
                            tel+=c.tel[i];
                            numerator+=c.tel[i];
                        }
                        for (int i=0; i<c.gc.length; i++) {
                            if (0.4f+0.02f*i>=0.48f && 0.4f+0.02f*(i+1)<=0.52f) {
                                gc+=c.gc[i];
                                denominator+=c.gc[i];
                            }
                        }
                        float kb=denominator==0 ? -1 : numerator/denominator*332_720_800f/1000f/46f;
                        String status=gc==0 ? "no_normalizing_reads" : kb>1_000_000 ? "out_of_range"
                                : kb==0 ? "no_telomeric_reads" : "estimated";
                        if (status.equals("estimated")) valid++;
                        details.printRecord(id,tel,gc,status);
                        var row=new ArrayList<Object>(List.of(id,c.library,c.sample,c.total,c.mapped,c.duplicates,
                                status.equals("estimated") ? display(kb) : UNKNOWN));
                        for (long n : c.tel) row.add(n);
                        for (long n : c.gc) row.add(n);
                        results.printRecord(row.toArray());
                    }
                }
                m.put("output_groups",groups.size());
                m.put("estimates",valid);
                if (valid<groups.size()) w.add((valid==0?"NO LENGTH ESTIMATES. ":"")+
                        (groups.size()-valid)+" groups have UNKNOWN length. Check diagnostics.tsv, coverage and settings. Never treat UNKNOWN as zero.");
                bam.check();
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See telseq --help.");
            return 2;
        }
    }

    private static String display(float length) {
        String text=String.format(Locale.ROOT,"%.6g",length);
        String[] parts=text.split("e",2);
        if (parts[0].contains(".")) parts[0]=parts[0].replaceFirst("\\.?0+$","");
        return String.join("e",parts);
    }

    private static String[] columns(int length) {
        var names=new ArrayList<>(List.of("ReadGroup","Library","Sample","Total","Mapped","Duplicates","LENGTH_ESTIMATE"));
        for (int i=0; i<=length/6; i++) names.add("TEL"+i);
        for (int i=0; i<10; i++) names.add("GC"+i);
        return names.toArray(String[]::new);
    }

    private static int repeats(String sequence, String motif) {
        int count=0;
        for (int i=sequence.indexOf(motif); i>=0; i=sequence.indexOf(motif,i+motif.length())) count++;
        return count;
    }

    private static final class Counts {
        final String sample, library;
        final long[] tel, gc=new long[10];
        long total, mapped, duplicates;

        Counts(String sample, String library, int length) {
            this.sample=sample;
            this.library=library;
            this.tel=new long[length/6+1];
        }

        boolean observe(SAMRecord record) throws IOException {
            total++;
            if (!record.getReadUnmappedFlag()) mapped++;
            if (record.getDuplicateReadFlag()) duplicates++;
            String seq=record.getReadString();
            int hits=Math.max(repeats(seq,"TTAGGG"),repeats(seq,"CCCTAA"));
            if (hits>=tel.length) return false;
            tel[hits]++;
            int count=0;
            for (int i=0; i<seq.length(); i++)
                if (seq.charAt(i)=='G' || seq.charAt(i)=='C') count++;
            // Upstream computes GC in double precision against single-precision boundaries.
            double fraction=(double)count/seq.length();
            if (fraction>=0.4f && fraction<=0.6f) {
                int bin=(int)Math.floor((fraction-0.4f)/0.02f);
                if (bin>=gc.length) throw new IOException("GC bin exceeds the TelSeq v0.0.2 range");
                gc[bin]++;
            }
            return true;
        }
    }

    private static Counts merge(Collection<Counts> groups, int length) {
        Counts result=new Counts(groups.iterator().next().sample,"",length);
        for (Counts c : groups) {
            result.total=Math.addExact(result.total,c.total);
            result.mapped=weighted(result.mapped,c.mapped,c.total);
            result.duplicates=weighted(result.duplicates,c.duplicates,c.total);
            for (int i=0; i<result.tel.length; i++) result.tel[i]=weighted(result.tel[i],c.tel[i],c.total);
            for (int i=0; i<result.gc.length; i++) result.gc[i]=weighted(result.gc[i],c.gc[i],c.total);
        }
        if (result.total!=0) {
            result.mapped/=result.total;
            result.duplicates/=result.total;
            for (int i=0; i<result.tel.length; i++) result.tel[i]/=result.total;
            for (int i=0; i<result.gc.length; i++) result.gc[i]/=result.total;
            result.total/=groups.size();
        }
        return result;
    }

    private static long weighted(long sum, long value, long total) {
        return Math.addExact(sum,Math.multiplyExact(value,total));
    }
}
