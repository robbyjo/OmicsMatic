/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

import org.jlinalg.cli.IsisManifest.Target;
import org.jlinalg.cli.IsisAlignment.Hit;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Research comparison for the R006 human AML panel operation. */
final class IsisPanel {
    private IsisPanel() {}

    record Read(String id, String bases, String quality, int mate) {}
    record Call(Read read, Target target, Hit hit, int mismatches, int candidates, int ties, String status) {
        boolean aligned() { return status.equals("aligned"); }
        boolean rev() { return target.reverse(read.mate); }
        int position() { return target.start()+hit.offset(); }
    }

    static Read next(BufferedReader reader,int mate,long index) throws IOException {
        String tag=reader.readLine();
        if (tag==null) return null;
        String seq=reader.readLine(), plus=reader.readLine(), quality=reader.readLine();
        String problem="Check four-line Phred+33 FASTQ record "+index+" for mate "+mate;
        if (quality==null || !tag.startsWith("@") || !plus.startsWith("+")
                || seq.length()!=quality.length() || seq.length()>4096 || !seq.matches("[ACGTNacgtn]+")
                || !quality.chars().allMatch(c->c>=33 && c<=126)) throw new IOException(problem);
        String[] fields=tag.substring(1).split("\\s+",2);
        String id=fields[0];
        if (id.endsWith("/1") || id.endsWith("/2")) {
            if (!id.endsWith("/"+mate)) throw new IOException(problem+" (mate suffix)");
            id=id.substring(0,id.length()-2);
        }
        if (fields.length>1 && (fields[1].startsWith("1:") || fields[1].startsWith("2:"))
                && !fields[1].startsWith(mate+":")) throw new IOException(problem+" (mate annotation)");
        if (id.isEmpty() || id.equals("*") || id.length()>254
                || !id.chars().allMatch(c->c>=33 && c<=126 && c!='@')) throw new IOException(problem+" (name)");
        return new Read(id,seq.toUpperCase(Locale.ROOT),quality,mate);
    }

    static int differences(String seq,String probe) {
        if (seq.length()<=probe.length()) return Integer.MAX_VALUE;
        int count=0;
        for (int i=0;i<probe.length();i++)
            if (seq.charAt(i)!=probe.charAt(i) && ++count>5) break;
        return count;
    }

    static String decision(Hit hit, int limit, boolean msr, int prefixErrors, int length) {
        if (hit.longest()>limit) return "indel_length";
        if (!msr) return hit.events()>3 ? "indel_count" : "aligned";
        int insert=hit.alignedRead()+hit.internalClip();
        if (insert<=30 ? (hit.substitutions()+prefixErrors)*10>length : hit.substitutions()*25>insert)
            return "substitutions";
        return hit.internalClip()*10>length ? "internal_clipping" : "aligned";
    }

    static Call call(Read read, List<Target> targets, boolean msr) {
        int limit=msr ? 10 : 25, candidates=0, ties=0, errors=-1;
        Hit best=null;
        Target selected=null;
        for (int allowed=1;allowed<=(msr ? 5 : 1);allowed+=4) {
            for (Target target:targets) {
                String probe=target.leader(read.mate);
                int mismatches=differences(read.bases,probe);
                if (mismatches>allowed) continue;
                candidates++;
                Hit h=IsisAlignment.align(read.bases,probe.length(),target.forward(),target.reverse(read.mate),limit);
                if (h==null) continue;
                if (best==null || h.score()>best.score()) {
                    best=h; selected=target; errors=mismatches; ties=1;
                } else if (h.score()==best.score()) ties++;
            }
            if (candidates>0) break;
        }
        String status=best==null ? (candidates==0 ? "no_probe" : "no_hit") :
                ties>1 ? "ambiguous" : decision(best,limit,msr,errors,read.bases.length());
        return new Call(read,selected,best,errors,candidates,ties,status);
    }

    static boolean proper(Call a, Call b) {
        return b!=null && a.aligned() && b.aligned() && a.target.row()==b.target.row();
    }

    static SAMRecord record(SAMFileHeader header, Call call, boolean paired) {
        SAMRecord rec=new SAMRecord(header);
        Read read=call.read;
        rec.setReadName(read.id);
        if (paired) {
            rec.setReadPairedFlag(true);
            rec.setFirstOfPairFlag(read.mate==1);
            rec.setSecondOfPairFlag(read.mate==2);
        }
        boolean reverse=call.aligned() && call.rev();
        rec.setReadString(reverse ? IsisManifest.rc(read.bases) : read.bases);
        rec.setBaseQualityString(reverse ? new StringBuilder(read.quality).reverse().toString() : read.quality);
        rec.setReadUnmappedFlag(!call.aligned());
        if (call.aligned()) {
            rec.setReadNegativeStrandFlag(reverse);
            rec.setReferenceName(call.target.chrom());
            rec.setAlignmentStart(call.position());
            rec.setMappingQuality(SAMRecord.UNKNOWN_MAPPING_QUALITY);
            rec.setCigarString(call.hit.cigar());
            rec.setAttribute("NM",call.hit.edits());
            rec.setAttribute("ZR",call.target.row());
        } else rec.setAttribute("ZF",call.status);
        return rec;
    }

    private static void emit(TableWriter t, Call c, long ord, boolean paired, boolean pairedOk,
                             long[][] counts, Map<String,Long> statuses) throws IOException {
        Target a=c.target;
        Hit h=c.hit;
        statuses.merge(c.status,1L,Long::sum);
        if (c.aligned()) {
            counts[a.row()-1][c.read.mate-1]++;
            if (pairedOk && c.read.mate==1) counts[a.row()-1][2]++;
        }
        t.printRecord(ord,c.read.id,c.read.mate,c.status,c.candidates,c.ties,
                a==null ? "" : c.mismatches, h==null ? "" : BigDecimal.valueOf(h.score(),4).toPlainString(),
                c.aligned() ? a.row() : "",c.aligned() ? a.a() : "",c.aligned() ? a.b() : "",
                c.aligned() ? a.number() : "", c.aligned() ? a.chrom() : "",c.aligned() ? c.position() : "",
                c.aligned() ? (c.rev() ? "-" : "+") : "",c.aligned() ? h.cigar() : "",c.aligned() ? h.edits() : "",
                h==null ? "" : h.substitutions(),h==null ? "" : h.events(),h==null ? "" : h.longest(),
                h==null ? "" : h.internalClip(),paired ? pairedOk : "");
    }

    static int run(Map<String,String> opts, PrintStream out, PrintStream err) {
        return execute("clone-tracking","isis",Map.of("out",FollowupSupport.required(opts,"out")),out,err,
                (dir,meta,warnings)->{
                    meta.put("options",opts);
                    warnings.add("Research comparison only. Original Isis execution skipped. R006 used hg38 but "
                            + "its release, panel manifest, scoring settings and patient inputs are unavailable.");
                    String profile=FollowupSupport.required(opts,"profile");
                    if (!Set.of("msr22","truseq").contains(profile))
                        throw new IOException("Choose --profile truseq or msr22");
                    boolean msr=profile.equals("msr22");
                    String build=FollowupSupport.required(opts,"build");
                    String layout=FollowupSupport.required(opts,"layout");
                    SAMFileHeader header=IsisManifest.header(build);
                    boolean paired=opts.containsKey("mates");
                    if (paired==opts.containsKey("read"))
                        throw new IOException("Specify either --mates R2.fastq for pairs or --read 1 or 2 for one file");
                    int mate=paired ? 1 : positive(opts.get("read"),"read");
                    if (mate>2) throw new IOException("Single FASTQ requires --read 1 or 2");
                    var panel=input(opts,"manifest");
                    var first=input(opts,"input");
                    var second=paired ? input(opts,"mates") : null;
                    if (paired && Files.isSameFile(first.path(),second.path()))
                        throw new IOException("Provide distinct mate FASTQ files");
                    meta.put("input_sha256",first.sha256());
                    if (paired) meta.put("mates_sha256",second.sha256());
                    meta.put("panel_sha256",panel.sha256());
                    var targets=IsisManifest.read(panel.path(),build,layout,header);
                    warnings.add("Check --layout against the Targets Sequence and assembly. A build label alone "
                            + "cannot verify probe coordinates. Scores use MiSeq Reporter v2.2 weights under both "
                            + "profiles. See isis.md for gap, soft clipping and tie conventions. MAPQ is unavailable.");
                    if (build.equals("hg19")) warnings.add("hg19 selected. Do not interpret these as R006 hg38 positions.");
                    meta.put("targets",targets.size());
                    var statuses=new TreeMap<String,Long>();
                    long[][] counts=new long[targets.size()][3];
                    long records=0,resolved=0,competing=0;
                    var factory=new SAMFileWriterFactory().setCreateIndex(true).setMaxRecordsInRam(50000)
                            .setTempDirectory(dir.toFile());
                    try (var r1=FollowupSupport.textReader(first.path());
                         var r2=paired ? FollowupSupport.textReader(second.path()) : null;
                         var bam=factory.makeBAMWriter(header,false,dir.resolve("reads.bam").toFile());
                         var t=output(dir,"reads.tsv","ordinal","read_id","mate","status","candidates","ties",
                                 "leader_errors","score","target_row","target_a","target_b","target_number",
                                 "chromosome","position","strand","cigar","nm","substitutions","indels","max_indel",
                                 "internal_clip","proper_pair")) {
                        while (true) {
                            Read a=next(r1,mate,records+1), b=paired ? next(r2,2,records+1) : null;
                            if (a==null && b==null) break;
                            if (paired && (a==null || b==null || !a.id.equals(b.id)))
                                throw new IOException("Check paired FASTQ order and count at record "+(records+1));
                            records++;
                            Call x=call(a,targets,msr), y=paired ? call(b,targets,msr) : null;
                            if (x.candidates>1) competing++;
                            if (paired && y.candidates>1) competing++;
                            boolean both=proper(x,y);
                            var s1=record(header,x,paired);
                            if (paired) {
                                var s2=record(header,y,true);
                                SamPairUtil.setMateInfo(s1,s2);
                                s1.setProperPairFlag(both);
                                s2.setProperPairFlag(both);
                                bam.addAlignment(s1);
                                bam.addAlignment(s2);
                                if (both) resolved++;
                            } else bam.addAlignment(s1);
                            emit(t,x,records,paired,both,counts,statuses);
                            if (paired) emit(t,y,records,true,both,counts,statuses);
                        }
                    }
                    if (records==0) throw new IOException("No FASTQ records");
                    if (!Files.isRegularFile(dir.resolve("reads.bai"))) throw new IOException("Missing BAM index");
                    try (var coverage=output(dir,"coverage.tsv","target_row","target_a","target_b","target_number",
                            "chromosome","insert_start","insert_end","r1","r2","proper_pairs")) {
                        for (var a:targets) {
                            var n=counts[a.row()-1];
                            coverage.printRecord(a.row(),a.a(),a.b(),a.number(),a.chrom(),a.start(),
                                    a.start()+a.forward().length()-1,n[0],n[1],paired ? n[2] : "");
                        }
                    }
                    long mapped=statuses.getOrDefault("aligned",0L);
                    try (var t=output(dir,"summary.tsv","metric","value")) {
                        t.printRecord("targets",targets.size());
                        t.printRecord("reads",paired ? records*2 : records);
                        t.printRecord("mapped",mapped);
                        t.printRecord("multiple_candidates",competing);
                        if (paired) {
                            t.printRecord("proper_pairs",resolved);
                            t.printRecord("unresolved_pairs",records-resolved);
                        }
                        for (var e:statuses.entrySet()) t.printRecord("status_"+e.getKey(),e.getValue());
                    }
                    meta.put("read_statuses",statuses);
                    if (competing>0) warnings.add(competing+" reads match multiple probe rows. Check candidates, "
                            + "ties and discordant mates. Read-through into the opposite probe can favor a longer target.");
                    if (mapped==0) warnings.add("NO_RESULT. No reads mapped. Check the original manifest, read orientation and profile.");
                    if (paired && resolved<records) warnings.add((records-resolved)
                            + " unresolved pairs. Inspect both mate decisions and target rows before downstream analysis.");
                    if (statuses.size()>1 || mapped==0)
                        warnings.add("Read outcomes "+statuses+". Review rejected reads in reads.tsv. Equal best targets are ambiguous.");
                    first.check();
                    if (paired) second.check();
                    panel.check();
                });
    }
}
