/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.omics.RiboWaltzOffsets;
import org.jlinalg.omics.RiboWaltzOffsets.*;

final class RibowaltzAnalysis {
    private RibowaltzAnalysis() {}

    static void run(String op,Map<String,String> options,Path dir, Map<String,Object> manifest,List<String> warnings) throws IOException {
        boolean place=op.equals("profile") || op.equals("apply");
        boolean start=FollowupSupport.bool(options,"start",true);
        int flanking=FollowupSupport.integer(options,"flanking",6,0,Integer.MAX_VALUE);
        String mode=options.getOrDefault("length-filter",op.equals("lengths")?"periodicity":"none");
        String end=options.getOrDefault("extremity","auto");
        if (!Set.of("none","periodicity","custom").contains(mode)) throw new IOException("--length-filter must be none, periodicity or custom");
        if (!mode.equals("custom") && (options.containsKey("min-length") || options.containsKey("max-length")))
            throw new IOException("Use --length-filter custom with --min-length and --max-length");
        if (mode.equals("custom") && !(options.containsKey("min-length") && options.containsKey("max-length")))
            throw new IOException("Provide both --min-length and --max-length for custom filtering");
        if (options.containsKey("periodicity-threshold") && !mode.equals("periodicity"))
            throw new IOException("Use --length-filter periodicity for --periodicity-threshold");
        int min=FollowupSupport.integer(options,"min-length",1,1,Integer.MAX_VALUE);
        int max=FollowupSupport.integer(options,"max-length",Integer.MAX_VALUE,min,Integer.MAX_VALUE);
        double threshold=Double.parseDouble(options.getOrDefault("periodicity-threshold","50"));
        if (!(threshold>=10 && threshold<=100)) throw new IOException("--periodicity-threshold must be 10 through 100 percent");
        var input=new RibowaltzInput(options,manifest,place);
        var samples=new LinkedHashMap<String,NavigableMap<Integer,LengthGroup>>();
        input.visit(r->samples.computeIfAbsent(r.sample(),k->new TreeMap<>()).computeIfAbsent(r.length(),k->new LengthGroup()).observe(r,start,flanking));
        if (input.conflictingCds>0) warnings.add(input.conflictingCds+" footprints disagreed with the annotation CDS bounds. Preserved read coordinates for offsets and sites; frame eligibility uses the separate annotation. Check transcript versions.");
        manifest.put("read_annotation_cds_disagreements",input.conflictingCds);
        if (samples.isEmpty()) throw new IOException("The input contains no footprints");
        var admitted=new LinkedHashMap<String,NavigableMap<Integer,LengthGroup>>();
        try (var t=VariantScoreAnalysis.output(dir,"lengths.tsv","sample","length","reads","anchor_reads",
                "end5_frame0","end5_frame1","end5_frame2","end3_frame0","end3_frame1","end3_frame2","kept")) {
            for (var entry:samples.entrySet()) {
                var keep=new TreeMap<Integer,LengthGroup>();
                for (var len:entry.getValue().entrySet()) {
                    var g=len.getValue();
                    boolean selected=switch(mode) {
                        case "periodicity" -> g.periodic(threshold);
                        case "custom" -> len.getKey()>=min && len.getKey()<=max;
                        default -> true;
                    };
                    if (selected) keep.put(len.getKey(),g);
                    t.printRecord(entry.getKey(),len.getKey(),g.total(),g.spanning(),
                        g.frame5(0),g.frame5(1),g.frame5(2),g.frame3(0),g.frame3(1),g.frame3(2),selected);
                }
                admitted.put(entry.getKey(),keep);
                if (keep.isEmpty()) {
                    String msg="No footprint length passed for sample "+entry.getKey()+". Inspect unfiltered endpoint counts with ribowaltz lengths, and check the threshold and CDS coordinates";
                    if (!op.equals("lengths")) throw new IOException(msg);
                    warnings.add(msg);
                }
            }
        }
        manifest.put("length_filter",mode);
        manifest.put("periodicity_threshold_percent",threshold);
        manifest.put("anchor",start?"start":"stop-minus-five");
        manifest.put("flanking",flanking);
        if (op.equals("lengths")) return;
        var offsets=new HashMap<String,Map<Integer,Offset>>();
        if (op.equals("apply")) {
            offsets=readOffsets(SpageCli.input(options,"offsets",manifest));
            for (var e:admitted.entrySet()) {
                var found=offsets.getOrDefault(e.getKey(),Map.of());
                if (!found.keySet().containsAll(e.getValue().keySet())) throw new IOException("Missing corrected offset for a retained length in sample "+e.getKey()+". Supply matching sample names and lengths or change the length filter");
            }
        } else {
            String anchor=start?"start":"stop";
            try (var t=VariantScoreAnalysis.output(dir,"offsets.tsv","length","total_percentage",anchor+"_percentage","around_"+anchor,
                    "offset_from_5","offset_from_3","corrected_offset_from_5","corrected_offset_from_3","sample");
                 var b=VariantScoreAnalysis.output(dir,"best-offsets.tsv","sample","extremity","offset")) {
                for (var entry:admitted.entrySet()) {
                    Estimate estimate;
                    try {estimate=RiboWaltzOffsets.estimate(entry.getValue(),end);}
                    catch(IllegalArgumentException e) {throw new IOException(entry.getKey()+": "+e.getMessage(),e);}
                    b.printRecord(entry.getKey(),estimate.end(),estimate.distance());
                    var byLength=new HashMap<Integer,Offset>();
                    for (var o:estimate.offsets()) {
                        byLength.put(o.length(),o);
                        t.printRecord(o.length(),o.totalPercentage(),o.sitePercentage(),o.aroundSite()?"T":"F",
                            o.tentative5()==null?"NA":o.tentative5(),o.tentative3()==null?"NA":o.tentative3(),
                            o.corrected5(),o.corrected3(),entry.getKey());
                    }
                    offsets.put(entry.getKey(),byLength);
                }
            }
        }
        if (!place) return;
        var bySample=offsets;
        try (var sites=new RibowaltzSites(dir,samples.keySet(),FollowupSupport.bool(options,"write-sites",true))) {
            input.visit(r->{
                if (!admitted.get(r.sample()).containsKey(r.length())) return;
                Offset offset=bySample.get(r.sample()).get(r.length());
                if (!offset.usable()) {sites.removed++;return;}
                sites.add(r,offset.corrected3(),input.annotation.get(r.transcript()));
            });
            sites.write(warnings);
            manifest.put("assigned_footprints",sites.retained);
            manifest.put("excluded_near_end",sites.removed);
            manifest.put("missing_frame_annotation",sites.unannotated);
            manifest.put("ineligible_frame_annotation",sites.frameIneligible);
        }
    }

    private static HashMap<String,Map<Integer,Offset>> readOffsets(Path file) throws IOException {
        var offsets=new HashMap<String,Map<Integer,Offset>>();
        try (var t=new GwasE2gTsv(file,"sample","length","corrected_offset_from_5","corrected_offset_from_3")) {
            while (t.next()) {
                int length=Integer.parseInt(t.get("length")),five=Integer.parseInt(t.get("corrected_offset_from_5")),
                    three=Integer.parseInt(t.get("corrected_offset_from_3"));
                if (length<1 || five<0 || three<0 || (long)five+three!=length-1L)
                    throw new IOException("Inconsistent supplied offsets on line "+t.line()+". Offsets from the two ends must sum to length minus one");
                var m=offsets.computeIfAbsent(t.get("sample"),k->new HashMap<>());
                if (m.putIfAbsent(length,new Offset(length,0,0,false,null,null,five,three))!=null)
                    throw new IOException("Duplicate sample and length on offset line "+t.line());
            }
        }
        return offsets;
    }
}
