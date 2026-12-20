/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.*;
import java.math.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.AnalysisFileSupport.field;
import static org.jlinalg.cli.AnalysisFileSupport.open;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Two successive allele scores for previously aligned human class I read pairs. */
final class PolysolverModel {
    private static final String FIELD="(?:0[1-9]|[1-9][0-9]+)";
    private static final Pattern ALLELE=Pattern.compile("hla_[abc]_"+FIELD+"_"+FIELD+"(?:_"+FIELD+"){0,2}[nlscaq]?");
    private static final Pattern PRIOR=Pattern.compile("hla_[abc]_[0-9]+_[0-9]+[a-z]?");
    private static final List<String> COLUMNS=List.of("Caucasian","Black","Asian");
    private static final double[][] SCORES=scores();
    private static final MathContext SERIALIZED=new MathContext(15,RoundingMode.HALF_EVEN);

    private final String population;
    private final Map<String,Double> frequencies=new HashMap<>();
    private final Map<Long,Double> inserts=new HashMap<>();
    private final NavigableMap<String,Candidate> candidates=new TreeMap<>();
    private long skipped,unpaired,ignored,missingInsert,duplicates;

    PolysolverModel(String population) throws IOException {
        if (!population.equals("Unknown") && !COLUMNS.contains(population))
            throw new IOException("Check --population against the frequency table headings");
        this.population=population;
    }

    private record Observation(String read,double bases,double insert) {}

    private static final class Candidate {
        final String name;
        final List<Observation> evidence=new ArrayList<>();
        final double prior;
        final boolean eligible;
        double score1,score2;

        Candidate(String name,double frequency,boolean unknown) {
            this.name=name;
            eligible=frequency>0;
            prior=unknown||!eligible?0:Math.log(frequency);
        }

        double score(boolean second) { return second?score2:score1; }
    }

    private void readFrequency(Path path) throws IOException {
        try (var rows=open(path,"Allele","Caucasian","Black","Asian")) {
            for (var r:rows) {
                String allele=field(r,"Allele");
                if (!PRIOR.matcher(allele).matches() || frequencies.containsKey(allele))
                    throw new IOException("Invalid or duplicate two-field prior key");
                double chosen=0;
                for (String key:COLUMNS) {
                    String v=field(r,key);
                    if (!v.matches("[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?"))
                        throw new IOException("Invalid allele frequency");
                    double value=Double.parseDouble(v);
                    if (!(value>=0 && value<=1)) throw new IOException("Frequency outside [0,1]");
                    if (key.equals(population) || population.equals("Unknown")) chosen=Math.max(chosen,value);
                }
                frequencies.put(allele,chosen);
            }
        }
        if (frequencies.isEmpty()) throw new IOException("No allele frequencies");
    }

    private Candidate candidate(String allele) {
        return candidates.computeIfAbsent(allele,key->{
            String[] f=key.split("_");
            String id=String.join("_",Arrays.copyOf(f,4));
            return new Candidate(key,frequencies.getOrDefault(id,0.0),population.equals("Unknown"));
        });
    }

    private void readInserts(Path path) throws IOException {
        boolean found=false;
        long total=0;
        try (var reader=FollowupSupport.textReader(path)) {
            String line;
            while ((line=reader.readLine())!=null) {
                if (!found) {
                    found=line.startsWith("insert_size\t");
                    continue;
                }
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f=line.split("\t",-1);
                if (f.length<2 || !f[0].matches("[0-9]+") || !f[1].matches("[0-9]+"))
                    throw new IOException("Check the first two insert histogram columns");
                long size=Long.parseLong(f[0]),n=Long.parseLong(f[1]);
                if (inserts.put(size,(double)n)!=null) throw new IOException("Duplicate histogram size");
                total=Math.addExact(total,n);
            }
        } catch (NumberFormatException | ArithmeticException e) {
            throw new IOException("Insert histogram count overflow");
        }
        if (total==0) throw new IOException("Missing or zero insert_size histogram");
        double sum=total;
        inserts.replaceAll((k,n)->n>0?Math.log(n/sum):0);
    }

    private static double[][] scores() {
        var values=new double[94][2];
        double scale=Math.exp(23);
        for (int q=0;q<values.length;q++) {
            double error=Math.pow(10,-q/10.0);
            values[q][0]=q==0?0:Math.log(scale*(1-error));
            values[q][1]=Math.log(scale*(error/3));
        }
        return values;
    }

    private static double bases(SAMRecord record) throws IOException {
        String md=record.getStringAttribute("MD");
        byte[] q=record.getBaseQualities();
        if (q.length==0 || md==null || !md.matches("[0-9]+(?:[A-Z][0-9]+)*"))
            throw new IOException("Need Phred+33 qualities and substitution-only MD values");
        int pos=0;
        double result=0;
        for (int i=0;i<md.length();) {
            int length=0;
            while (i<md.length() && Character.isDigit(md.charAt(i))) {
                long next=10L*length+md.charAt(i++)-'0';
                if (next>q.length-pos) throw new IOException("MD longer than qualities");
                length=(int)next;
            }
            for (int j=0;j<length;j++) result+=quality(q[pos++],0);
            if (i<md.length()) {
                if (pos==q.length) throw new IOException("Extra MD mismatch");
                result+=quality(q[pos++],1);
                i++;
            }
        }
        if (pos!=q.length || record.getCigar().getReadLength()!=q.length)
            throw new IOException("MD, CIGAR and quality lengths differ");
        return result;
    }

    private static double quality(byte q,int mismatch) throws IOException {
        if (q<0 || q>93) throw new IOException("Base quality outside 0 to 93");
        return SCORES[q][mismatch];
    }

    private static boolean usable(SAMRecord r) {
        return r.getReadPairedFlag() && !r.getReadUnmappedFlag() && !r.getMateUnmappedFlag()
                && Objects.equals(r.getReferenceIndex(),r.getMateReferenceIndex())
                && !r.getCigarString().matches(".*[ID*].*");
    }

    // The next pass consumes Perl's printed likelihood components (15 significant digits).
    private static double serialized(double x) { return new BigDecimal(x,SERIALIZED).doubleValue(); }

    private void pair(SAMRecord one,SAMRecord two) throws IOException {
        if (!usable(one)||!usable(two)||!one.getReferenceName().equals(two.getReferenceName())) {
            skipped++;
            return;
        }
        if (one.getFirstOfPairFlag()==two.getFirstOfPairFlag() ||
                one.getSecondOfPairFlag()==two.getSecondOfPairFlag() ||
                one.getFirstOfPairFlag()==one.getSecondOfPairFlag()) throw new IOException("Invalid mate flags");
        String name=one.getReferenceName(),id=one.getReadName();
        if (!ALLELE.matcher(name).matches()) throw new IOException("Supply class I allele alignments, not genomic coordinates");
        if (id.equals("*") || id.startsWith("lik")) throw new IOException("Missing or reserved read name prefix");
        Candidate c=candidate(name);
        if (!c.eligible) { ignored++; return; }
        double likelihood=bases(one)+bases(two);
        long size=Math.abs((long)one.getInferredInsertSize());
        if (!inserts.isEmpty() && !inserts.containsKey(size)) missingInsert++;
        double insert=inserts.getOrDefault(size,0.0);
        c.evidence.add(new Observation(id,serialized(likelihood),serialized(insert)));
        c.score1+=likelihood+insert;
    }

    private void readAlignments(Path path) throws IOException {
        var factory=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT);
        try (var records=factory.open(path.toFile())) {
            if (records.type().name().equalsIgnoreCase("CRAM")) throw new IOException("Supply SAM or BAM");
            SAMRecord previous=null;
            for (var row:records) {
                if (previous!=null && row.getReadName().equals(previous.getReadName())
                        && Objects.equals(row.getReferenceIndex(),previous.getReferenceIndex())) {
                    pair(previous,row);
                    previous=null;
                } else {
                    if (previous!=null) unpaired++;
                    previous=row;
                }
            }
            if (previous!=null) unpaired++;
        } catch (RuntimeException e) {
            throw new IOException("Cannot read paired HLA alignments. Check the header, fields and tags.");
        }
    }

    private static Candidate best(List<Candidate> choices,boolean second,List<String> warnings,String locus) {
        Candidate winner=null;
        int ties=0;
        boolean exponential=false;
        for (Candidate c:choices) {
            if (!c.eligible || c.evidence.isEmpty()) continue;
            double magnitude=Math.abs(c.score(second));
            exponential|=magnitude>0 && (magnitude<1e-4 || magnitude>=1e15);
            if (winner==null || c.score(second)>winner.score(second)) {
                winner=c;
                ties=1;
            } else if (c.score(second)==winner.score(second)) ties++;
        }
        if (exponential) warnings.add(locus+" pass "+(second?"2":"1")+" includes extreme scores. "
                +"Check the numerical ranking manually. The original sort -n can ignore exponents.");
        if (ties>1) warnings.add(locus+" pass "+(second?"2":"1")+" has "+ties+
                " tied scores. The first allele by C-locale identifier order was used. Inspect scores.tsv.");
        return winner;
    }

    private void secondPass(List<Candidate> alleles,Candidate winner) {
        Map<String,Double> first=new HashMap<>();
        for (Observation pair:winner.evidence)
            if (first.put(pair.read,pair.bases)!=null) duplicates++;
        for (Candidate c:alleles) {
            if (!c.eligible) continue;
            double total=0;
            for (Observation pair:c.evidence) {
                double v=pair.bases,u=first.getOrDefault(pair.read,0.0);
                // The release adds the insert term in pass two only for shared nonzero observations.
                total+=u!=0 && v!=0 ? v/(u+v)*v+pair.insert:v;
            }
            c.score2=serialized(total+c.prior);
        }
    }

    void type(Path alignments,Path frequency,Path histogram,Path dir,Map<String,Object> meta,
              List<String> warnings) throws IOException {
        readFrequency(frequency);
        if (histogram!=null) readInserts(histogram);
        readAlignments(alignments);
        for (Candidate c:candidates.values()) c.score1=serialized(c.score1+c.prior);
        List<String> results=new ArrayList<>();
        int used=0;
        try (var scores=output(dir,"scores.tsv","locus","allele","eligible","pairs","log_prior",
                "first","second","first_winner","second_winner")) {
            for (char gene:new char[]{'a','b','c'}) {
                String locus="HLA-"+Character.toUpperCase(gene);
                var choices=candidates.values().stream().filter(c->c.name.charAt(4)==gene).toList();
                Candidate one=best(choices,false,warnings,locus);
                Candidate two=null;
                if (one!=null) {
                    secondPass(choices,one);
                    two=best(choices,true,warnings,locus);
                }
                if (one==null || two==null || one.score1<=0 || two.score2<=0) {
                    warnings.add(locus+" lacks positive, eligible pair support for both calls. Check the "
                            +"candidate set, frequencies, adjacent mates and depths.");
                } else {
                    results.add(locus+"\t"+one.name+"\t"+two.name+"\n");
                }
                for (Candidate c:choices) {
                    used=Math.addExact(used,c.evidence.size());
                    scores.printRecord(locus,c.name,c.eligible?1:0,c.evidence.size(),c.prior,c.score1,c.score2,
                            c==one?1:0,c==two?1:0);
                }
            }
        }
        meta.put("population",population);
        meta.put("aligned_candidates",candidates.size());
        meta.put("scored_pairs",used);
        meta.put("excluded_pairs",skipped);
        meta.put("unpaired_records",unpaired);
        meta.put("frequency_excluded_pairs",ignored);
        meta.put("missing_insert_sizes",missingInsert);
        meta.put("repeated_winner_reads",duplicates);
        meta.put("called_loci",results.size());
        if (results.size()==3) Files.writeString(dir.resolve("winners.hla.txt"),String.join("",results));
        else warnings.add(0,"NO_RESULT. Incomplete three-locus call. No winner file written. Review scores.tsv.");
        if (ignored!=0) warnings.add(ignored+" pairs excluded for zero or absent frequency support.");
        if (unpaired+skipped>0) warnings.add(unpaired+" unmatched records and "+skipped+
                " unusable pairs excluded. Check candidate-specific name sorting and indels.");
        if (missingInsert>0) warnings.add(missingInsert+" unlisted insert sizes had a zero log contribution.");
        if (duplicates>0) warnings.add(duplicates+" repeated first-winner read identifiers. Only the last "
                +"entry per identifier contributes to shared-read weighting.");
        warnings.add("Check all candidate scores. Missing candidates cannot be inferred. This algorithm "
                +"does not phase loci or establish clinical HLA status.");
    }
}
