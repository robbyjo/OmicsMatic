/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.List;
import java.util.Objects;
import org.jlinalg.genetics.PlinkBedDataset.Sample;

/**
 * Streaming non-PAR X and raw Y screening for human SNP-major BED datasets.
 * See PLINK 1.9 (27 Sep 2026), plink_filter.c and plink_misc.c sexcheck().
 * Codes are those used by PLINK. A flag alone does not establish a sample swap.
 */
public final class PlinkSexCheck {
    /** X alone, X with Y consistency checks, or Y counts alone. */
    public enum Mode { X, YCOUNT, Y_ONLY }

    /** Coordinate cutoffs used by PLINK --split-x. SPLIT trusts existing chromosome codes. */
    public enum Regions {
        NCBI36(2709521,154584237), GRCh37(2699520,154931044), GRCh38(2781479,155701383),
        SPLIT(0,Long.MAX_VALUE);
        private final long left, right;
        Regions(long left, long right) { this.left=left; this.right=right; }
        /** Applies only to markers labelled X (not XY). */
        public boolean nonPar(long position) {
            return pseudoautosomalRegion(position) == 0;
        }
        /** PLINK split-X interval (1 or 2), or zero outside PAR and for pre-split X. */
        public int pseudoautosomalRegion(long position) {
            if (position < 0) throw new IllegalArgumentException("Invalid X position");
            if (this == SPLIT) return 0;
            return position <= left ? 1 : position >= right ? 2 : 0;
        }
    }

    /** F boundaries are strict. Y observation boundaries are inclusive. */
    public record Settings(Mode mode, double femaleMaxF, double maleMinF, int femaleMaxY, int maleMinY,
                           boolean nonfounders, boolean keepAlleleOrder, boolean mafSucc) {
        public Settings {
            Objects.requireNonNull(mode);
            if (!(femaleMaxF>0 && femaleMaxF<=maleMinF && maleMinF<1))
                throw new IllegalArgumentException("Require 0 < female-max-f <= male-min-f < 1");
            if (femaleMaxY<0 || maleMinY<0 || Math.max(femaleMaxY,maleMinY)>2147483646
                    || (mode==Mode.Y_ONLY && femaleMaxY>=maleMinY))
                throw new IllegalArgumentException("Use Y thresholds from 0 to 2147483646, female < male for y-only");
        }

        /** Default PLINK 1.9 thresholds for a particular mode. */
        public static Settings defaults(Mode mode) {
            return new Settings(mode, .2, .8, 0, mode==Mode.Y_ONLY ? 1 : 0, false, false, false);
        }

        /** Returns 0 for unresolved calls. In Y_ONLY the value of f is ignored. */
        public int classify(double f, int yCalls) {
            if (yCalls<0 || Double.isInfinite(f)) throw new IllegalArgumentException("Invalid screening statistic");
            if (mode==Mode.Y_ONLY) return yCalls>=maleMinY ? 1 : yCalls<=femaleMaxY ? 2 : 0;
            if (f>maleMinF && (mode==Mode.X || yCalls>=maleMinY)) return 1;
            if (f<femaleMaxF && (mode==Mode.X || yCalls<=femaleMaxY)) return 2;
            return 0;
        }
    }

    /** Outcome for an X marker in the supplied panel. */
    public enum Decision { USED, ALL_MISSING, FREQUENCY_LIMIT }
    /** Frequency before any major-allele flip and the actual frequency used to calculate F. */
    public record Locus(int called, int referenceCopies, double a2Frequency, double frequency,
                        int maleHeterozygotes, Decision decision) { }
    /** Full precision quantities per sample. F is undefined for Y-only and all-missing X. */
    public record Result(Sample sample, int calledX, int heterozygotes, double expectedHeterozygotes,
                         double f, int yCalls, int inferred) {
        /** PLINK reports unknown recorded and unknown inferred codes as problems. */
        public boolean concordant() { return inferred!=0 && sample.sex()==inferred; }
    }

    /** Four independent rejection rules from P210, separate from PLINK's STATUS column. */
    public record P210(boolean unknownSex, boolean femaleHighF, boolean maleLowF, boolean lowY,
                       boolean unavailableF) {
        /** A known exclusion takes precedence over an unevaluable F statistic. */
        public String decision() {
            if (unknownSex || femaleHighF || maleLowF || lowY) return "FLAG_EXCLUSION";
            return unavailableF ? "UNRESOLVED" : "NO_FLAG";
        }
    }

    /** The phenotype sex must be supplied independently of the FAM code. */
    public static P210 reviewP210(int reported, double f, int yCalls) {
        if (reported<0 || reported>2 || yCalls<0 || Double.isInfinite(f))
            throw new IllegalArgumentException("Check the phenotype sex code, F and Y calls");
        return new P210(reported==0, reported==2 && f>=.6, reported==1 && f<.6,
                f>.6 && yCalls<100, Double.isNaN(f));
    }

    private final List<Sample> samples;
    private final Settings options;
    private final int[] missing, heterozygotes, yCalls;
    private final double[] missingExpected;
    private final boolean[] reference, male;
    private int used, ySites;
    private double sumExpected;

    /** Supply participants in BED order. Stream selected rows in BIM order. */
    public PlinkSexCheck(List<Sample> samples, Settings settings) {
        this.samples=List.copyOf(samples);
        options=Objects.requireNonNull(settings);
        int n=this.samples.size();
        if (n==0 || n>1_000_000) throw new IllegalArgumentException("Use 1 to 1,000,000 samples");
        missing=new int[n]; heterozygotes=new int[n]; yCalls=new int[n];
        missingExpected=new double[n]; reference=new boolean[n]; male=new boolean[n];
        for (int i=0;i<n;i++) {
            Sample s=this.samples.get(i);
            if (s.sex()<0 || s.sex()>2) throw new IllegalArgumentException("Use FAM codes 0, 1 or 2");
            reference[i]=s.founder() || settings.nonfounders();
            male[i]=s.sex()==1;
        }
    }

    private void check(byte[] row) {
        if (row.length!=(samples.size()+3)/4) throw new IllegalArgumentException("Unexpected packed BED row length");
    }
    private static int code(byte[] row, int i) { return (row[i>>2] >> (2*(i&3))) & 3; }

    /**
     * Use a null suppliedA2 to estimate from the sample. Male heterozygotes contribute to
     * the heterozygosity count, even though they contribute no reference allele copies.
     */
    public Locus addX(byte[] packed, Double suppliedA2) {
        if (options.mode()==Mode.Y_ONLY) throw new IllegalStateException("No X in y-only mode");
        check(packed);
        if (suppliedA2!=null && !(suppliedA2>=0 && suppliedA2<=1))
            throw new IllegalArgumentException("Expected A2 frequency in [0,1]");
        int called=0, copies=0, a2=0, haploidHet=0;
        for (int i=0;i<samples.size();i++) {
            int x=code(packed,i);
            if (x==1) continue;
            called++;
            if (male[i] && x==2) { haploidHet++; continue; }
            if (!reference[i]) continue;
            int ploidy=male[i] ? 1 : 2;
            copies+=ploidy;
            if (x==2) a2++;
            else if (x==3) a2+=ploidy;
        }
        int prior=options.mafSucc() ? 1 : 0;
        double raw=suppliedA2!=null ? suppliedA2 : copies==0 ? .5 : (a2+prior)/(double)(copies+2*prior);
        double p=raw<.5 && !options.keepAlleleOrder() ? 1-raw : raw;
        Decision d=called==0 ? Decision.ALL_MISSING :
                (p<1e-8 || p>1-1e-8) ? Decision.FREQUENCY_LIMIT : Decision.USED;
        if (d==Decision.USED) {
            // Match the upstream global expected homozygosity sum and per-person offsets.
            // Reassociating the sum can move an F that is exactly on a decision boundary.
            double hom=1-2*p*(1-p);
            sumExpected+=hom;
            used=Math.incrementExact(used);
            for (int i=0;i<samples.size();i++) {
                int x=code(packed,i);
                if (x==1) { missing[i]++; missingExpected[i]+=hom; }
                else if (x==2) heterozygotes[i]++;
            }
        }
        return new Locus(called,copies,raw,p,haploidHet,d);
    }

    /** Count raw nonmissing Y genotypes for every person, including heterozygous calls. */
    public int addY(byte[] packed) {
        if (options.mode()==Mode.X) throw new IllegalStateException("No Y in X-only mode");
        check(packed);
        ySites=Math.incrementExact(ySites);
        int called=0;
        for (int i=0;i<samples.size();i++) if (code(packed,i)!=1) {
            yCalls[i]++; called++;
        }
        return called;
    }

    public int xSites() { return used; }
    public int ySites() { return ySites; }

    /** The original ycount mode permits an absent Y panel, with a warning from the caller. */
    public void validate() {
        if (options.mode()!=Mode.Y_ONLY && used==0)
            throw new IllegalArgumentException("No usable polymorphic non-PAR X sites. Review build, marker mask and frequencies");
        if (options.mode()==Mode.Y_ONLY && ySites==0)
            throw new IllegalArgumentException("y-only requires Y markers. Check the panel and marker list");
    }

    /** Calculate a sample's result at the current end of the stream. */
    public Result result(int index) {
        validate();
        int called=used-missing[index];
        double expected=called-(sumExpected-missingExpected[index]);
        if (called>0 && !(expected>0))
            throw new IllegalStateException("Degenerate expected X heterozygosity. Review marker frequencies and missing calls");
        double f=called==0 ? Double.NaN : (expected-heterozygotes[index])/expected;
        return new Result(samples.get(index),called,heterozygotes[index],expected,f,yCalls[index],
                options.classify(f,yCalls[index]));
    }
}
