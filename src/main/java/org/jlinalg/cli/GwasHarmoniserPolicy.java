/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import static org.jlinalg.cli.GwasHarmoniserReference.*;

final class GwasHarmoniserPolicy {
    static final String NA="#NA";
    private static final Set<String> MISSING=Set.of("","#na","na","nan",".","-","none","null","nil");
    final double threshold, maf;
    final String method, mode, afField;
    final long seed;

    GwasHarmoniserPolicy(Map<String,String> o) throws IOException {
        threshold=FollowupSupport.number(o,"threshold",0.99);
        maf=FollowupSupport.number(o,"infer-maf-threshold",0.42);
        method=o.getOrDefault("consensus-method","full");
        mode=o.getOrDefault("palin-mode","consensus");
        afField=o.getOrDefault("af-field","AF_NFE");
        seed=Long.parseLong(o.getOrDefault("seed","1"));
        if (!(threshold>=0 && threshold<=1) || !(maf>=0 && maf<=0.5))
            throw new IOException("Set --threshold in [0,1] and --infer-maf-threshold in [0,0.5]");
        if (!Set.of("full","two-stage").contains(method)) throw new IOException("Choose full or two-stage for --consensus-method");
        if (!Set.of("consensus","forward","reverse","drop","infer").contains(mode)) throw new IOException("Unknown --palin-mode");
        if (afField.isBlank() || afField.contains("=") || afField.contains(";")) throw new IOException("Supply a VCF INFO field name for --af-field");
    }

    static boolean missing(String v) { return v==null || MISSING.contains(v.strip().toLowerCase(Locale.ROOT)); }
    static String clean(String v) { return missing(v) ? NA : v; }
    static Double number(String value,String field) throws IOException {
        if (missing(value)) return null;
        try {
            return switch (value.strip().toLowerCase(Locale.ROOT)) {
                case "inf","+inf","infinity","+infinity" -> Double.POSITIVE_INFINITY;
                case "-inf","-infinity" -> Double.NEGATIVE_INFINITY;
                default -> Double.parseDouble(value.strip());
            };
        } catch (NumberFormatException e) { throw new IOException("Invalid numeric "+field+": "+value); }
    }
    static Double effectNumber(String value,String field) throws IOException {
        Double x=number(value,field);
        if (x==null) return null;
        if (x==0) return Double.MIN_NORMAL;
        return x==Double.POSITIVE_INFINITY ? Double.MAX_VALUE : x;
    }
    static Double frequency(String value,String field) throws IOException {
        Double x=number(value,field);
        if (x!=null && !(x>=0 && x<=1)) throw new IOException("Frequency "+field+" is outside [0,1]");
        return x;
    }
    static String numeric(Double x) { return x==null ? NA : Double.toString(x); }

    static final class Counts {
        long forward,reverse,palindromic,invalid,unmatched;
        void add(String strand) {
            switch (strand) {
                case "forward" -> forward++;
                case "reverse" -> reverse++;
                case "palindromic" -> palindromic++;
                case "invalid" -> {invalid++; unmatched++;}
                case "unmatched" -> unmatched++;
                default -> throw new IllegalArgumentException("Unknown strand category "+strand);
            }
        }
        long informative() { return forward+reverse; }
        double forwardRate() { return (double)forward/informative(); }
        double reverseRate() { return (double)reverse/informative(); }
        String fullMode(double t) {
            if (informative()==0) return "drop";
            if (forwardRate()>=t) return "forward";
            if (reverseRate()>=t) return "reverse";
            return "drop";
        }
        String screenMode(double t) {
            if (informative()==0) return "drop";
            double low=1-10*(1-t);
            if (forwardRate()>=low) return forwardRate()>=0.995 ? "forward" : "rerun";
            if (reverseRate()>=low) return reverseRate()>=0.995 ? "reverse" : "rerun";
            return "drop";
        }
    }

    record Outcome(int code,boolean swapped) { boolean accepted() { return code<=13 && code!=9; } }

    Outcome decide(Match m,String effect,Double eaf,String palin) throws IOException {
        if (m.code()!=0) return new Outcome(m.code(),false);
        boolean reverse=m.strand().equals("reverse");
        int base=reverse ? 12 : 10;
        if (m.strand().equals("palindromic")) {
            if (palin.equals("drop")) return new Outcome(9,false);
            if (palin.equals("infer")) {
                Double refAf=frequency(m.variant().af(),afField);
                if (refAf==null || eaf==null || eaf==0) return new Outcome(17,false);
                if (Math.min(eaf,1-eaf)>maf || Math.min(refAf,1-refAf)>maf) return new Outcome(18,false);
                reverse=(eaf>=0.5)!=(refAf>=0.5);
                base=reverse ? 3 : 1;
            } else {
                reverse=palin.equals("reverse");
                base=reverse ? 7 : 5;
            }
        }
        boolean swap=(reverse ? reverseComplement(effect) : effect).equals(m.variant().ref());
        return new Outcome(base+(swap ? 1 : 0),swap);
    }
}
