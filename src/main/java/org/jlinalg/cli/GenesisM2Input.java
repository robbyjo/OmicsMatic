/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.Unavailable;

/** Join in input order. The fitted marker count K and panel denominator M are distinct. */
final class GenesisM2Input {
    private GenesisM2Input() {}

    record Input(double[] z,double[] n,double[] ld,int[] nstar,int[][] tags,String[] snps,
                 long records,long unmatched,long lowN,long outsideHm3,long extreme,
                 long repeated,long missedTags,long selfTags,double cutoff) {}

    private static final class Marker {
        final String id, neighbors;
        final int chr,bp,count;
        final double score;
        final boolean hm3;
        int index=-1;
        double z,n;

        Marker(String id,int chr,int bp,int count,double score,String neighbors,boolean hm3) {
            this.id=id;
            this.chr=chr;
            this.bp=bp;
            this.count=count;
            this.score=score;
            this.neighbors=neighbors;
            this.hm3=hm3;
        }
    }

    record Settings(String panel,boolean filter,int m,int nonPar,int par,int autosome,boolean sensitivity) {
        boolean study() { return !panel.isEmpty(); }
        boolean x() { return panel.equals("X"); }
        boolean accept(int chr) { return !study() || (x() ? chr==23 || chr==25 : chr<=22); }
    }

    private static long idNumber(String id) throws IOException {
        if (id.length()<3 || !id.startsWith("rs") || id.charAt(2)=='0')
            throw new IOException("Use canonical rs identifiers in the LD reference. Check "+id);
        for (int i=2;i<id.length();i++) if (id.charAt(i)<'0' || id.charAt(i)>'9')
            throw new IOException("Check the reference rs identifier "+id);
        try { return Long.parseLong(id,2,id.length(),10); }
        catch (NumberFormatException e) { throw new IOException("Out-of-range reference identifier "+id); }
    }

    private static Map<String,Marker> panel(Pin pin,Settings settings) throws IOException {
        var map=new HashMap<String,Marker>();
        try (var file=open(pin.path(),"SNP","CHR","BP","Nstar","LD.score.correct","TaggingSNPs","HM3")) {
            for (var r:file) {
                String id=field(r,"SNP");
                idNumber(id);
                int chr=positive(field(r,"CHR"),"CHR"), bp=positive(field(r,"BP"),"BP");
                if (!settings.accept(chr))
                    throw new IOException("Use the "+settings.panel+" LD panel. Unexpected chromosome for "+id);
                int count=positive(field(r,"Nstar"),"Nstar");
                double score=number(field(r,"LD.score.correct"),"LD.score.correct");
                if (score<0) throw new IOException("Negative LD score at "+id);
                boolean hm3=switch (field(r,"HM3")) {
                    case "1" -> true;
                    case "0" -> false;
                    default -> throw new IOException("Set HM3 to 0 or 1 for "+id);
                };
                String tags=field(r,"TaggingSNPs");
                if (count>tags.length()) throw new IOException("Check Nstar at "+id);
                if (map.putIfAbsent(id,new Marker(id,chr,bp,count,score,tags,hm3))!=null)
                    throw new IOException("Duplicate LD reference ID "+id);
            }
        }
        pin.check();
        if (map.isEmpty()) throw new Unavailable("Empty reference. Supply a matching panel");
        if (settings.study() && map.size()!=settings.m)
            throw new IOException("Expected all "+settings.m+" markers in the R051 "+settings.panel+" reference");
        return map;
    }

    // Type 7 quantile. Include all selected summary rows before LD/HM3 filtering.
    static double quantile90(NavigableMap<Double,Long> frequency,long total) {
        double index=.9*(total-1);
        long floor=(long)index;
        double a=Double.NaN;
        long seen=0;
        for (var entry:frequency.entrySet()) {
            seen+=entry.getValue();
            if (seen<=floor) continue;
            if (Double.isNaN(a)) a=entry.getKey();
            if (seen>Math.ceil(index)) return a+(entry.getKey()-a)*(index-floor);
        }
        throw new IllegalArgumentException("Check the sample size distribution");
    }

    static Input prepare(Pin stats,Pin reference,Settings settings,List<String> warnings) throws IOException {
        var map=panel(reference,settings);
        var ordered=new ArrayList<Marker>();
        var sizes=new TreeMap<Double,Long>();
        long records=0,unmatched=0,moved=0,derived=0;
        String[] required=settings.study() ? new String[]{"SNP","CHR","BP","BETA","SE"} : new String[]{"SNP","Z","N"};
        try (var file=open(stats.path(),required)) {
            boolean isPar=file.getHeaderNames().contains("IS_PAR");
            for (var row:file) {
                int chr=0;
                if (settings.study()) {
                    chr=positive(field(row,"CHR"),"CHR");
                    if (chr>23) throw new IOException("Use the original BOLT coding 1–22 and 23 for X");
                    if (!settings.accept(chr)) continue;
                }
                String id=field(row,"SNP");
                Marker marker=map.get(id);
                double z,n;
                if (settings.study()) {
                    int bp=positive(field(row,"BP"),"BP");
                    double se=number(field(row,"SE"),"SE");
                    if (!(se>0)) throw new IOException("Require a positive SE at "+id);
                    z=number(field(row,"BETA"),"BETA")/se;
                    if (!Double.isFinite(z)) throw new IOException("Unrepresentable Z at "+id);
                    if (marker!=null) {
                        if (chr!=marker.chr && !(chr==23 && marker.chr==25))
                            throw new IOException("Chromosome disagrees with the LD reference at "+id);
                        if (marker.bp!=bp) moved++;
                    }
                    if (settings.x()) {
                        boolean par=marker!=null && marker.chr==25;
                        if (isPar) {
                            boolean flagged=switch(field(row,"IS_PAR")) {
                                case "yes" -> true;
                                case "no" -> false;
                                default -> throw new IOException("Specify IS_PAR as yes or no at "+id);
                            };
                            if (marker!=null && flagged!=par)
                                throw new IOException("IS_PAR disagrees with the reference at "+id);
                            par=flagged;
                        } else if (marker!=null) derived++;
                        else if (settings.nonPar!=settings.par)
                            throw new IOException("Supply IS_PAR for unmatched X rows with different regional counts. "
                                    +"The full N distribution is required before filtering");
                        n=par ? settings.par : settings.nonPar;
                    } else n=settings.autosome;
                } else {
                    n=number(field(row,"N"),"N");
                    z=number(field(row,"Z"),"Z");
                    if (!(n>0)) throw new IOException("Require positive effective N at "+id);
                }
                records++;
                sizes.merge(n,1L,Long::sum);
                if (marker==null) { unmatched++; continue; }
                // Retain distinct summary rows for multi-allelic sites. The original
                // join preserves order when repeated IDs are consecutive.
                if (marker.n>0) {
                    if (!ordered.get(ordered.size()-1).id.equals(id))
                        throw new IOException("Group rows for "+id+" together in summary data before fitting");
                    marker=new Marker(id,marker.chr,marker.bp,marker.count,marker.score,marker.neighbors,marker.hm3);
                }
                marker.z=z;
                marker.n=n;
                ordered.add(marker);
            }
        }
        stats.check();
        if (records==0) throw new Unavailable("No summary rows in the requested region. Verify chromosome coding");
        if (moved>0) warnings.add(moved+" matched rsIDs differ in BP. Matching follows rsID. Check the genome builds.");
        if (derived>0) warnings.add("The summary file lacks IS_PAR. Used study LD chromosome 25 for PAR and 23 for non-PAR on "
                +derived+" matched rows. Verify regional assignments.");
        if (unmatched>0) warnings.add(unmatched+" summary rows had no matching LD record. Check rsID coverage.");
        double floor=settings.filter?.67*quantile90(sizes,records):0;
        int size=0;
        long low=0,outside=0,extreme=0,maximumId=0,repeated=0;
        for (var marker:ordered) {
            if (marker.n<floor) { low++; continue; }
            if (settings.filter && !marker.hm3) { outside++; continue; }
            if (settings.filter && marker.z*marker.z>80) { extreme++; continue; }
            // modification_loc in the original C++ maps each tag to its last retained row.
            if (map.put(marker.id,marker).index>=0) repeated++;
            marker.index=size++;
            maximumId=Math.max(maximumId,idNumber(marker.id));
        }
        if (repeated>0) warnings.add(repeated+" repeated summary rows retained. Tags resolve to the last retained "
                +"row for each rsID. Verify that repeated rows represent distinct observations.");
        if (size<2) throw new Unavailable("Fewer than two usable SNPs. Check LD overlap, sample sizes and filters");
        double[] z=new double[size], n=new double[size], ld=new double[size];
        int[] nstar=new int[size];
        int[][] tags=new int[size][];
        String[] snps=new String[size];
        long missing=0,self=0,beyond=0;
        for (var marker:ordered) {
            int i=marker.index;
            if (i<0) continue;
            z[i]=marker.z;
            n[i]=marker.n;
            ld[i]=marker.score;
            snps[i]=marker.id;
            nstar[i]=marker.count;
            int[] matched=new int[marker.count];
            int kept=0,count=0;
            String list=marker.neighbors;
            for (int start=0;start<=list.length();) {
                int end=list.indexOf(',',start);
                if (end<0) end=list.length();
                if (++count>marker.count) throw new IOException("Excess tags at "+marker.id);
                String key=list.substring(start,end);
                Marker neighbor=map.get(key);
                if (neighbor==null || neighbor.index<0) {
                    if (idNumber(key)>maximumId) beyond++;
                    missing++;
                } else {
                    matched[kept++]=neighbor.index;
                    if (i==neighbor.index) self++;
                }
                start=end+1;
            }
            if (count!=marker.count) throw new IOException("Tag count differs from Nstar at "+marker.id);
            tags[i]=kept==count ? matched : Arrays.copyOf(matched,kept);
        }
        if (missing>0) warnings.add(missing+" tag occurrences lack a retained SNP, including "+beyond
                +" beyond the largest retained rs number. They contribute no neighbor score to J. Nstar is unchanged.");
        return new Input(z,n,ld,nstar,tags,snps,records,unmatched,low,outside,extreme,repeated,missing,self,floor);
    }
}
