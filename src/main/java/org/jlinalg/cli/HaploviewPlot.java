/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Color;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

final class HaploviewPlot {
    private HaploviewPlot() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.println("""
                    haploview plot --ld pairs.LD --info markers.info --out NEW_DIRECTORY
                      [--color standard|rsq] [--values dprime|rsq|none] [--format svg|png|both]
                      [--highlight MARKER] [--blocks original.GABRIELblocks] [--title TEXT] [--zoom full|medium|small]
                    Use one locus, with markers in genomic order. --info accepts Broad marker/position
                    rows or the markers.tsv from haploview pairs. Color and numeric values are independent.
                    map-cells.tsv records statistics, fills and label text. map-markers.tsv records positions.
                    """);
            return 0;
        }
        try {
            var opts=FollowupSupport.options(args,Set.of("ld","info","out","blocks","title","format","color","values","zoom","highlight"));
            return VariantScoreAnalysis.execute("Haploview","plot",opts,out,err,(dir,manifest,warnings)-> {
                String color=choice(opts,"color","standard","rsq");
                String values=choice(opts,"values","dprime","rsq","none");
                String format=choice(opts,"format","svg","png","both");
                String zoom=choice(opts,"zoom","full","medium","small");
                int pitch=switch (zoom) {case "full" -> 50; case "medium" -> 24; default -> 12;};
                Path info=HaploviewMapData.input(opts,"info");
                Path ld=HaploviewMapData.input(opts,"ld");
                Path blocks=opts.containsKey("blocks") ? HaploviewMapData.input(opts,"blocks") : null;
                var data=HaploviewMapData.load(info,ld,blocks);
                var chart=new HaploviewMapChart(data,opts.getOrDefault("title","Pairwise linkage disequilibrium"),color,values,pitch,opts.get("highlight"));
                long missingFill=0;
                try (var cells=VariantScoreAnalysis.output(dir,"map-cells.tsv","L1","L2","Dprime","LOD","r2","center_x","center_y","fill","label");
                     var markers=VariantScoreAnalysis.output(dir,"map-markers.tsv","marker","ordinal","bp","track_x","marker_x","highlighted")) {
                    for (int i=0;i<data.markers.size();i++) {
                        var m=data.markers.get(i);
                        markers.printRecord(m.id(),m.ordinal(),m.bp(),chart.physicalX(i),chart.markerX(i),chart.highlighted(i));
                    }
                    for (var p:data.pairs) {
                        Color fill=chart.fill(p);
                        if (fill==null) missingFill++;
                        cells.printRecord(data.markers.get(p.left()).id(),data.markers.get(p.right()).id(),
                                present(p.dprime()),present(p.lod()),present(p.rsq()),chart.centerX(p),chart.centerY(p),
                                fill==null ? "." : String.format(Locale.ROOT,"#%06X",fill.getRGB() & 0xffffff),chart.label(p));
                    }
                }
                long n=data.markers.size(), absent=n*(n-1)/2-data.pairs.size();
                if (absent>0 || missingFill>0)
                    warnings.add(absent+" pair(s) absent from the LD table and "+missingFill+" row(s) without the selected color statistic. These cells retain the background. Check the distance cutoff, sample counts and excluded markers if unexpected.");
                if (data.markers.get(0).bp()==data.markers.get(data.markers.size()-1).bp())
                    warnings.add("All physical positions coincide. The genomic track uses one coordinate; the LD cells follow marker order.");
                if (!format.equals("png")) chart.save(dir.resolve("map.svg"),"svg");
                if (!format.equals("svg")) chart.save(dir.resolve("map.png"),"png");
                manifest.put("markers",n);manifest.put("supplied_pairs",data.pairs.size());
                manifest.put("absent_pairs",absent);manifest.put("uncolored_pairs",missingFill);
                manifest.put("imported_blocks",data.blocks.size());manifest.put("color",color);manifest.put("values",values);
                manifest.put("width",chart.getWidth());manifest.put("height",chart.getHeight());manifest.put("zoom",zoom);
                manifest.put("ld_sha256",FollowupSupport.hash(ld));manifest.put("marker_sha256",FollowupSupport.hash(info));
                if (blocks!=null)manifest.put("block_file_sha256",FollowupSupport.hash(blocks));
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See haploview plot --help.");
            return 2;
        }
    }

    private static Object present(double value) { return Double.isFinite(value) ? value : "."; }

    private static String choice(Map<String,String> opts,String key,String... allowed) {
        String value=opts.getOrDefault(key,allowed[0]);
        if (!Arrays.asList(allowed).contains(value)) throw new IllegalArgumentException("--"+key+" requires "+String.join(", ",allowed));
        return value;
    }
}
