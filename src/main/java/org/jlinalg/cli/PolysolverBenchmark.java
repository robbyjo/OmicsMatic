/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Compare complete two-field class I calls against independent, unphased allele pairs. */
final class PolysolverBenchmark {
    private PolysolverBenchmark() {}

    private static final String DATA="truth_a1\ttruth_a2\ttruth_b1\ttruth_b2\ttruth_c1\ttruth_c2"
            +"\tcall_a1\tcall_a2\tcall_b1\tcall_b2\tcall_c1\tcall_c2";
    private static final Pattern ALLELE=Pattern.compile("[ABC]\\*[0-9]{2,3}:[0-9]{2,3}");

    private static IOException error(long line,String message) {
        return new IOException("Benchmark line "+line+". "+message);
    }

    private static String identifier(String s,long line,String field) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.equals(".") || s.equals("NA")
                || s.chars().anyMatch(Character::isISOControl))
            throw error(line,"Check "+field+" identifier");
        return s;
    }

    private static String allele(String value,char locus,long line) throws IOException {
        if (!ALLELE.matcher(value).matches() || value.charAt(0)!=locus)
            throw error(line,"Expected a single two-field HLA-"+locus+" code in each truth and call column");
        return value;
    }

    /** Counts for one sample. Distinct species and multiplicities are different denominators. */
    private static final class Score {
        long truth,called,shared,copies,homo,matchedHomo,total;

        void observe(String a,String b,String x,String y) {
            boolean same=a.equals(b);
            truth+=same ? 1 : 2;
            called+=x.equals(y) ? 1 : 2;
            if (a.equals(x) || a.equals(y)) shared++;
            if (!same && (b.equals(x) || b.equals(y))) shared++;
            int direct=(a.equals(x)?1:0)+(b.equals(y)?1:0);
            int reverse=(a.equals(y)?1:0)+(b.equals(x)?1:0);
            int matches=Math.max(direct,reverse);
            copies+=matches;
            total+=2;
            if (same) {
                homo++;
                if (matches==2) matchedHomo++;
            }
        }
    }

    private static String rate(long n,long d) {
        return d==0 ? "NA" : Double.toString((double)n/d);
    }

    private static String mean(double sum,long n) {
        return n==0 ? "NA" : Double.toString(sum/n);
    }

    private static final class Totals {
        final Score counts=new Score();
        long samples,perfectSensitivity,perfectPrecision,perfectAccuracy;
        double sensitivitySum,precisionSum,accuracySum;

        void add(Score s) {
            samples++;
            counts.truth+=s.truth;
            counts.called+=s.called;
            counts.shared+=s.shared;
            counts.copies+=s.copies;
            counts.total+=s.total;
            counts.homo+=s.homo;
            counts.matchedHomo+=s.matchedHomo;
            sensitivitySum+=(double)s.shared/s.truth;
            precisionSum+=(double)s.shared/s.called;
            accuracySum+=(double)s.copies/s.total;
            if (s.shared==s.truth) perfectSensitivity++;
            if (s.shared==s.called) perfectPrecision++;
            if (s.copies==s.total) perfectAccuracy++;
        }

        Map<String,String> metrics(long persons) {
            var v=new LinkedHashMap<String,String>();
            v.put("samples",Long.toString(samples));
            v.put("persons",Long.toString(persons));
            v.put("true_species",Long.toString(counts.truth));
            v.put("called_species",Long.toString(counts.called));
            v.put("correct_species",Long.toString(counts.shared));
            v.put("incorrect_species",Long.toString(counts.called-counts.shared));
            v.put("missed_species",Long.toString(counts.truth-counts.shared));
            v.put("correct_copies",Long.toString(counts.copies));
            v.put("total_copies",Long.toString(counts.total));
            v.put("homozygous",Long.toString(counts.homo));
            v.put("correct_homozygous",Long.toString(counts.matchedHomo));
            v.put("sensitivity",rate(counts.shared,counts.truth));
            v.put("precision",rate(counts.shared,counts.called));
            v.put("accuracy",rate(counts.copies,counts.total));
            v.put("homozygous_success",rate(counts.matchedHomo,counts.homo));
            v.put("mean_sensitivity",mean(sensitivitySum,samples));
            v.put("mean_precision",mean(precisionSum,samples));
            v.put("mean_accuracy",mean(accuracySum,samples));
            v.put("perfect_sensitivity",Long.toString(perfectSensitivity));
            v.put("perfect_precision",Long.toString(perfectPrecision));
            v.put("perfect_accuracy",Long.toString(perfectAccuracy));
            v.put("perfect_sensitivity_fraction",rate(perfectSensitivity,samples));
            v.put("perfect_precision_fraction",rate(perfectPrecision,samples));
            v.put("perfect_accuracy_fraction",rate(perfectAccuracy,samples));
            return v;
        }
    }

    private static final String SAMPLE_FIELDS="sample person true_species called_species correct_species "
            +"incorrect_species missed_species correct_copies total_copies homozygous correct_homozygous "
            +"sensitivity precision accuracy homozygous_success perfect_sensitivity perfect_precision perfect_accuracy";

    static void run(Path input,Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        Totals all=new Totals();
        Totals[] loci={new Totals(),new Totals(),new Totals()};
        Set<String> samples=new HashSet<>(),persons=new HashSet<>();
        boolean linked;
        try (var reader=FollowupSupport.textReader(input);
             var out=output(dir,"samples.tsv",SAMPLE_FIELDS.split(" "))) {
            String header=reader.readLine();
            linked=("sample\tperson\t"+DATA).equals(header);
            if (!linked && !("sample\t"+DATA).equals(header))
                throw error(1,"Use sample, optional person, truth_a1 through truth_c2 and call_a1 through call_c2 in order");
            int base=linked ? 2 : 1;
            long line=1;
            for (String row;(row=reader.readLine())!=null;) {
                line++;
                String[] fields=row.split("\t",-1);
                if (fields.length!=base+12) throw error(line,"Check column count and missing cells");
                String sample=identifier(fields[0],line,"sample");
                String person=linked ? identifier(fields[1],line,"person") : sample;
                if (!samples.add(sample)) throw error(line,"Duplicate sample identifier");
                persons.add(person);
                var s=new Score();
                for (int gene=0;gene<3;gene++) {
                    char locus=(char)('A'+gene);
                    int k=base+gene*2;
                    String a=allele(fields[k],locus,line),b=allele(fields[k+1],locus,line);
                    String x=allele(fields[k+6],locus,line),y=allele(fields[k+7],locus,line);
                    var part=new Score();
                    part.observe(a,b,x,y);
                    loci[gene].add(part);
                    s.observe(a,b,x,y);
                }
                all.add(s);
                out.printRecord(sample,person,s.truth,s.called,s.shared,s.called-s.shared,s.truth-s.shared,
                        s.copies,s.total,s.homo,s.matchedHomo,rate(s.shared,s.truth),rate(s.shared,s.called),
                        rate(s.copies,s.total),rate(s.matchedHomo,s.homo),
                        s.shared==s.truth?1:0,s.shared==s.called?1:0,s.copies==s.total?1:0);
            }
        }
        var results=all.metrics(persons.size());
        try (var summary=output(dir,"summary.tsv","metric","value");
             var byLocus=output(dir,"loci.tsv",("locus "+String.join(" ",results.keySet())).split(" "))) {
            for (var e:results.entrySet()) summary.printRecord(e.getKey(),e.getValue());
            for (int i=0;i<3;i++) {
                var row=new java.util.ArrayList<String>();
                row.add(Character.toString('A'+i));
                row.addAll(loci[i].metrics(persons.size()).values());
                byLocus.printRecord(row.toArray());
            }
        }
        meta.put("benchmark",results);
        meta.put("person_column",linked);
        if (samples.isEmpty()) warnings.add("NO_RESULT. No samples. Supply complete two-field truth and calls.");
        if (samples.size()!=persons.size())
            warnings.add("Repeated persons retained. All means and perfect fractions weight each sample once.");
        if (!linked) warnings.add("No person column. Each sample counts as a separate person.");
        if (!samples.isEmpty() && all.counts.homo==0)
            warnings.add("No homozygous truth pairs. Homozygous success is NA.");
        warnings.add("Benchmark only. Check that truth was determined independently. Keep samples.tsv private. "
                +"Sensitivity and precision count distinct alleles per sample and locus. Accuracy counts both copies.");
    }
}
