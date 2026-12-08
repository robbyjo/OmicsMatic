/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.time.Instant;
import java.util.*;
import org.apache.commons.math3.special.Erf;

/** Read decisions and Bayesian consensus for the leeHom revisions used by the Ranis and Shimao studies. */
final class LeehomKernel {
    static final Set<String> OPTIONS=Set.of("revision","ancient-dna","trim-cutoff","adapter-forward","adapter-reverse",
            "chimeras","location","scale","key1","key2","allow-missing","quality-offset","seed");
    record Result(char code,String sequence,String quality,int overlap) {}
    private static final Result KEEP=new Result(' ',"","",0), KEY=new Result('K',"","",0), DIMER=new Result('D',"","",0);
    private static final double RANDOM=LeehomScores.RANDOM, RATIO=Math.log10(1.0/20);
    private static final LeehomScores SCORE=LeehomScores.INSTANCE;
    private static final String DEFAULT_FORWARD="AGATCGGAAGAGCACACGTCTGAACTCCAGTCACIIIIIIIATCTCGTATGCCGTCTTCTGCTTG";
    private static final String DEFAULT_REVERSE="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT";
    private static final String DEFAULT_CHIMERAS="ACACTCTTTCCCTACACGTCTGAACTCCAG,ACACTCTTTCCCACACGTCTGAACTCCAGT,"
            +"ACACTCTTTCCCTACACACGTCTGAACTCC,CTCTTTCCCTACACGTCTGAACTCCAGTCA,GAAGAGCACACGTCTGAACTCCAGTCACII,"
            +"GAGCACACGTCTGAACTCCAGTCACIIIII,GATCGGAAGAGCACACGTCTGAACTCCAGT,AGATCGGAAGAGCACACGTCTGAACTCCAG,"
            +"AGAGCACACGTCTGAACTCCAGTCACIIII,ACACGTCTGAACTCCAGTCACIIIIIIIAT,GTGCACACGTCTGAACTCCAGTCACIIIII,"
            +"AGCACACGTCTGAACTCCAGTCACIIIIII,CGTATGCCGTCTTCTGCTTGAAAAAAAAAA";
    private final String forward, reverse, key1, key2, revision;
    private final List<String> chimeras;
    private final double[] density, survival;
    private final int cutoff, support, offset;
    private final boolean ancient, allowMissing, directConsensus;
    private final long seed;
    private final LeehomRandom random;

    static LeehomKernel fromOptions(Map<String,String> opts) { return new LeehomKernel(opts); }
    private LeehomKernel(Map<String,String> opts) {
        String source=opts.getOrDefault("revision","1.1.5");
        revision=switch(source) {
            case "p025","1.1.5","v.1.1.5","31f16ec94400ffc6c2fdd8879b0b0c09fa8a12e0" -> "1.1.5";
            case "p071","fa36f20","fa36f20cd8720ebb596c155a8ea1bdd716a7e69e" -> "fa36f20";
            default -> throw new IllegalArgumentException("--revision must be 1.1.5 or fa36f20");
        };
        directConsensus=revision.equals("fa36f20");
        String a=opts.getOrDefault("adapter-forward",DEFAULT_FORWARD).toUpperCase(Locale.ROOT);
        forward=padded(a); reverse=padded(opts.getOrDefault("adapter-reverse",DEFAULT_REVERSE).toUpperCase(Locale.ROOT));
        var seq=new ArrayList<String>();
        boolean included=false;
        for (String c:opts.getOrDefault("chimeras",DEFAULT_CHIMERAS).toUpperCase(Locale.ROOT).split(",",-1)) {
            if (c.isEmpty()) break;
            included |= c.equals(a);
            String clean=c.replace(" ","");
            if (!clean.isEmpty()) seq.add(padded(clean));
        }
        if (!included && !a.isEmpty()) seq.add(padded(a));
        chimeras=List.copyOf(seq);
        key1=opts.getOrDefault("key1","").toUpperCase(Locale.ROOT);
        String k2=opts.getOrDefault("key2","");
        key2=k2.isEmpty()?key1:k2.toUpperCase(Locale.ROOT);
        allowMissing=FollowupSupport.bool(opts,"allow-missing",false);
        offset=FollowupSupport.integer(opts,"quality-offset",33,33,64);
        if (offset!=33 && offset!=64) throw new IllegalArgumentException("--quality-offset must be 33 or 64");
        boolean prior=opts.containsKey("location");
        if (prior!=opts.containsKey("scale")) throw new IllegalArgumentException("Supply --location and --scale together for a lognormal length prior");
        boolean requestedAncient=FollowupSupport.bool(opts,"ancient-dna",false);
        int requestedCutoff=FollowupSupport.integer(opts,"trim-cutoff",1,0,Integer.MAX_VALUE);
        ancient=prior || requestedAncient;
        cutoff=prior?1:requestedCutoff; support=prior?1:10;
        if (prior) {
            double mu=FollowupSupport.number(opts,"location",0), sigma=FollowupSupport.number(opts,"scale",0);
            if (sigma<=0) throw new IllegalArgumentException("--scale must be positive");
            density=new double[1000]; survival=new double[1000];
            for (int i=0;i<density.length;i++) {
                double x=Math.max(i,1), z=(Math.log(x)-mu)/sigma;
                density[i]=(-.5*z*z-Math.log(sigma*Math.sqrt(2*Math.PI)*x))/Math.log(10);
                survival[i]=Math.log10(.5*Erf.erfc(z/Math.sqrt(2)));
            }
        } else { density=null; survival=null; }
        seed=opts.containsKey("seed")?Long.parseLong(opts.get("seed")):Instant.now().getNano()/1000L;
        random=new LeehomRandom(seed);
        if (!directConsensus) SCORE.advanceInitialization(random);
    }

    long seed() { return seed; }
    String revision() { return revision; }
    private static String padded(String s) { return s.length()>30?s:s+"I".repeat(31-s.length()); }
    private record Read(String seq,String text,int[] q) { int size() { return q.length; } }
    private Read read(String seq,String text,int skip) {
        if (seq.length()!=text.length()) throw new IllegalArgumentException("Sequence and quality lengths differ");
        seq=seq.substring(skip); text=text.substring(skip);
        int[] q=new int[seq.length()];
        for (int i=0;i<q.length;i++) {
            LeehomScores.base(seq.charAt(i));
            int raw=text.charAt(i)-offset;
            if (raw<0 || raw>=LeehomScores.Q) throw new IllegalArgumentException("Quality outside the historical Phred lookup range 0..63; check --quality-offset");
            q[i]=Math.max(2,raw);
        }
        return new Read(seq,text,q);
    }
    private static int edits(String read,String key) {
        int compared=Math.min(read.length(),key.length()), dist=key.length()-compared;
        for (int i=0;i<compared;i++) if (read.charAt(i)!=key.charAt(i)) dist++;
        return dist;
    }
    int[] keys(String a,String b) {
        if (b!=null && a.isEmpty()) return new int[]{0,0};
        int n=key1.length(), m=b==null?0:key2.length();
        boolean ok1=a.startsWith(key1), ok2=b==null || b.startsWith(key2);
        if (ok1 && ok2) return new int[]{n,m};
        if (allowMissing) {
            if ((ok2 && a.length()>=n && edits(a,key1)==1) || (b!=null && ok1 && b.length()>=m && edits(b,key2)==1))
                return new int[]{n,m};
            if (ok2 && n>0 && a.startsWith(key1.substring(1))) return new int[]{n-1,m};
            if (ok1 && b!=null && m>0 && b.startsWith(key2.substring(1))) return new int[]{n,m-1};
        }
        return null;
    }
    private boolean chimera(Read read) {
        double baseline=read.size()*RANDOM;
        for (String c:chimeras) for (int start=0;start<2;start++) {
            int n=Math.min(read.size(),c.length()-start);
            if (n<=0) continue;
            double score=0;
            for (int i=0;i<n;i++) {
                char a=c.charAt(start+i);
                score+=a=='I' || a==read.seq.charAt(i)?SCORE.match[read.q[i]]:SCORE.mismatch[read.q[i]];
            }
            if (score+(read.size()-n)*RANDOM>baseline) return true;
        }
        return false;
    }
    private static final class Search {
        double best, second=-Double.MAX_VALUE;
        int length=-1, bestMatches, matches;
        Search(double baseline) { best=baseline; }
        void consider(double score,int fragment) {
            if (score>best) { second=best;best=score;length=fragment;bestMatches=matches; }
            else if (score>second) second=score;
        }
        boolean confident() { return length>=0 && second-best<RATIO; }
    }
    private static double adapter(Read r,String adapter,int start,Search search) {
        int n=Math.min(30,r.size()-start), sumQ=0;
        double likelihood=0;
        for (int i=0;i<n;i++) {
            int q=r.q[start+i]; char a=adapter.charAt(i); sumQ+=q;
            if (a=='I' || a==r.seq.charAt(start+i)) { search.matches++; likelihood+=SCORE.match[q]; }
            else likelihood+=SCORE.mismatch[q];
            if (i==9 && likelihood-10*RANDOM < -8) {
                int left=n-10, meanQ=sumQ/10;
                likelihood+=left*.75*SCORE.mismatch[meanQ]+left*.25*SCORE.match[meanQ];
                break;
            }
        }
        return likelihood+(r.size()-start-n)*RANDOM;
    }

    private double nullPrior(int index) {
        if (survival==null) return 0;
        if (index<0 || index>=survival.length)
            throw new IllegalArgumentException("Fragment index outside the original lognormal prior table (0..999); check read lengths and --trim-cutoff");
        return survival[index];
    }
    Result single(String seq,String qual) {
        int[] skip=keys(seq,null);
        if (skip==null) return KEY;
        var a=read(seq,qual,skip[0]);
        if (chimera(a)) return DIMER;
        int stop=a.size()-cutoff;
        if (stop<0) throw new IllegalArgumentException("Single-end read is shorter than --trim-cutoff after key removal");
        var search=new Search(a.size()*RANDOM+nullPrior(stop));
        for (int n=0;n<stop;n++) {
            search.matches=0;
            double score=n*RANDOM+adapter(a,forward,n,search);
            search.consider(density==null?score:score+density[n],n);
        }
        if (!search.confident()) return KEEP;
        if (search.length<5) return DIMER;
        return new Result(' ',a.seq.substring(0,search.length),a.text.substring(0,search.length),0);
    }
    Result pair(String seq1,String qual1,String seq2,String qual2) {
        int[] skip=keys(seq1,seq2);
        if (skip==null) return KEY;
        var a=read(seq1,qual1,skip[0]); var b=read(seq2,qual2,skip[1]);
        if (chimera(a)) return DIMER;
        int max=Math.max(a.size(),b.size()), limit=2*max-support;
        var search=new Search(a.size()*RANDOM+b.size()*RANDOM+nullPrior(limit));
        char[] rc=new char[b.size()]; int[] rq=new int[b.size()];
        for (int i=0;i<rc.length;i++) { rc[i]=LeehomScores.complement(b.seq.charAt(b.size()-1-i)); rq[i]=b.q[b.size()-1-i]; }
        int stop=ancient?limit:Math.min(limit,max+1);
        for (int n=0;n<stop;n++) {
            search.matches=0;
            double score=0;
            if (n<a.size()) score+=adapter(a,forward,n,search);
            if (n<b.size()) score+=adapter(b,reverse,n,search);
            double overlap=0;
            for (int i=0,j=b.size()-n;i<n;i++,j++) {
                if (i<a.size() && j>=0 && j<b.size()) {
                    if (a.seq.charAt(i)==rc[j]) { search.matches++; overlap+=SCORE.pairMatch[a.q[i]][rq[j]]; }
                    else overlap+=SCORE.pairMismatch[a.q[i]][rq[j]];
                }
                overlap+=RANDOM;
            }
            score+=overlap;
            search.consider(density==null?score:score+density[n],n);
        }
        if (!search.confident() || search.bestMatches<support || search.length==0) return KEEP;
        return consensus(a,rc,rq,search.length);
    }
    private Result consensus(Read a,char[] rc,int[] rq,int n) {
        var sequence=new StringBuilder(n); var quality=new StringBuilder(n); int overlap=0;
        for (int i=0,j=rc.length-n;i<n;i++,j++) {
            char base; int q;
            if (i<a.size() && j>=0 && j<rc.length) {
                char first=a.seq.charAt(i), second=rc[j];
                int q1=a.q[i], q2=rq[j];
                base=first;
                if (first!=second) {
                    int choice=directConsensus?SCORE.posteriorChoice(first,second,q1,q2):Integer.compare(q1,q2);
                    if (choice==0) {
                        boolean highDraw=random.nextInt()>=0x40000000;
                        // Shimao's revision replaces its first candidate on a high tie draw.
                        // Release 1.1.5 chooses the first observed mate on the same draw.
                        base=directConsensus ? (highDraw?second:first) : (highDraw?first:second);
                    } else if (choice<0) base=second;
                }
                q=SCORE.quality(first,second,q1,q2);
                overlap++;
            } else if (i<a.size()) { base=a.seq.charAt(i); q=a.q[i]; }
            else if (j>=0 && j<rc.length) { base=rc[j]; q=rq[j]; }
            else throw new IllegalArgumentException("Best fragment has a gap uncovered by either mate; check read lengths");
            sequence.append(base); quality.append((char)Math.min(126,offset+q));
        }
        return new Result(' ',sequence.toString(),quality.toString(),overlap);
    }
}
