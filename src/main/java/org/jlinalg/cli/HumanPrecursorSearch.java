/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

/** Closed precursor search for a human tryptic digest. No fragmentation model is assumed. */
final class HumanPrecursorSearch {
    // Integer microdaltons. Matrix Science monoisotopic residues plus fixed +57.021460 on C.
    static final long WATER=18_010565, OX=15_994900, AC=42_010600;
    static final long ISOTOPE=10_033548378L; // tenths of a nanodalton
    static int residue(char c) {
        return switch (c) {
            case 'A' -> 71037114; case 'R' -> 156101111; case 'N' -> 114042927;
            case 'D' -> 115026943; case 'C' -> 103009185+57021460; case 'E' -> 129042593;
            case 'Q' -> 128058578; case 'G' -> 57021464; case 'H' -> 137058912;
            case 'I','L' -> 113084064; case 'K' -> 128094963; case 'M' -> 131040485;
            case 'F' -> 147068414; case 'P' -> 97052764; case 'S' -> 87032028;
            case 'T' -> 101047679; case 'U' -> 150953630; case 'W' -> 186079313;
            case 'Y' -> 163063320; case 'V' -> 99068414;
            case 'X','B','Z' -> 0;
            default -> throw new IllegalArgumentException("Invalid protein residue "+c);
        };
    }
    static boolean cut(char c) { return c=='K'||c=='R'; }
    static void check(boolean ok,String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }
    static String field(String text,String name) {
        check(text!=null && !text.isBlank() && text.equals(text.strip()) &&
                text.chars().noneMatch(Character::isISOControl),"Invalid "+name);
        return text;
    }
    static long measured(String value) {
        BigDecimal x=new BigDecimal(field(value,"neutral mass"));
        check(x.compareTo(BigDecimal.valueOf(1,10))>=0 && x.compareTo(BigDecimal.valueOf(1000000))<=0 && x.scale()<=28,
                "Expected a positive neutral mass up to 1000000 Da, at most 28 decimal places");
        return x.movePointRight(10).setScale(0,java.math.RoundingMode.HALF_EVEN).longValueExact();
    }
    static int positive(String value,String name) {
        int n=Integer.parseInt(value);
        check(n>0,name+" must be positive");
        return n;
    }

    record Profile(int hundredths,int[] isotopes,int variableLimit,boolean blockProline,
                   boolean clip,boolean acetyl,String decoyPrefix,boolean residues) {
        static Profile parse(Map<String,String> opts) {
            var window=new BigDecimal(opts.getOrDefault("ppm","20"));
            check(window.signum()>0 && window.compareTo(BigDecimal.valueOf(100))<=0 && window.scale()<=2,
                    "--ppm must be positive and at most 100 with up to two decimals");
            var shifts=new TreeSet<Integer>();
            for (String s:opts.getOrDefault("isotopes","0/1/2").split("/",-1)) {
                int k=Integer.parseInt(s);
                check(k>=-2 && k<=4 && shifts.add(k),"Provide unique isotope offsets from -2 to 4, separated by /");
            }
            String basis=opts.getOrDefault("mass-basis","final");
            check(basis.equals("final") || basis.equals("residues"),"Use --mass-basis final or residues");
            return new Profile(window.movePointRight(2).intValueExact(),shifts.stream().mapToInt(i->i).toArray(),
                    FollowupSupport.integer(opts,"variable-limit",3,0,4),
                    FollowupSupport.bool(opts,"block-proline",false),FollowupSupport.bool(opts,"clip-m",true),
                    FollowupSupport.bool(opts,"acetyl",true),field(opts.getOrDefault("decoy-prefix","rev_"),"decoy prefix"),basis.equals("residues"));
        }
    }

    static final class Hit {
        final String peptide,protein;
        final Set<String> alternatives=new HashSet<>();
        final Set<String> exactIds=new HashSet<>(),isobaricIds=new HashSet<>();
        final Set<Integer> modified=new TreeSet<>();
        final Map<String,Double> scores=new HashMap<>();
        int oxidations,acetyl,missed,matched,total,declared;
        double massdiff,reported;
        long calculated;
        Hit(String peptide,String protein) {
            this.peptide=field(peptide,"peptide");
            this.protein=field(protein,"protein");
            calculated=WATER;
            for (int j=0;j<peptide.length();j++) {
                char c=peptide.charAt(j);
                int m=residue(c);
                check(m>0,"Ambiguous residue in reported peptide");
                calculated+=m;
                if (j+1<peptide.length() && cut(c)) missed++;
            }
        }
    }

    static final class Query {
        final int index,charge;
        final String spectrum;
        final long observed;
        String uncalibrated="";
        Hit hit;
        long targets,decoys,same,primary,alternative;
        Query(String id,String name,String z,String mass) {
            index=positive(id,"index");
            spectrum=field(name,"spectrum");
            charge=positive(z,"charge");
            observed=measured(mass);
        }
    }

    static List<Query> table(Path file) throws IOException {
        List<Query> queries=new ArrayList<>();
        try (var r=FollowupSupport.textReader(file)) {
            check("index\tspectrum\tcharge\tobserved_mass".equals(r.readLine()),
                    "Required columns are index, spectrum, charge, observed_mass, tab-separated");
            String line;
            while ((line=r.readLine())!=null) {
                String[] f=line.split("\t",-1);
                check(f.length==4,"Expected four query columns on line "+(queries.size()+2));
                queries.add(new Query(f[0],f[1],f[2],f[3]));
            }
        }
        return queries;
    }

    private final Profile profile;
    private final List<Query> original;
    private final Query[] sorted;
    private final BufferedWriter candidates;
    private long eligible,skipped,examined,matched,clipped,proteinCount,decoyCount;

    HumanPrecursorSearch(Profile profile,List<Query> input,BufferedWriter candidates) {
        this.profile=profile;
        this.original=input;
        this.candidates=candidates;
        check(!input.isEmpty(),"No query records");
        Set<String> names=new HashSet<>();
        Set<Integer> ids=new HashSet<>();
        for (Query q:input) check(ids.add(q.index)&&names.add(q.spectrum),"Repeated index or spectrum");
        sorted=input.toArray(Query[]::new);
        Arrays.sort(sorted,Comparator.comparingLong(q->q.observed));
    }

    private int lowerBound(long value) {
        int lo=0,hi=sorted.length;
        while (lo<hi) {
            int mid=(lo+hi)>>>1;
            if (sorted[mid].observed<value) lo=mid+1;
            else hi=mid;
        }
        return lo;
    }

    private static int choose(int n,int k) {
        int result=1;
        for (int j=1;j<=k;j++) result=result*(n+1-j)/j;
        return result;
    }

    /** Count by protein occurrence and modification composition, retaining localization multiplicity. */
    private void window(String id,String seq,int start,int end,boolean decoy,int ox,int ac,int nMet,long mass)
            throws IOException {
        if (!profile.residues && (mass<500_000000L || mass>5000_000000L)) return;
        eligible++;
        // Compare in units of 10^-10 Da. Floor the radius because the observations are integral.
        long radius=mass*profile.hundredths/10000L;
        for (int isotope:profile.isotopes) {
            long center=mass*10000L+ISOTOPE*isotope;
            if (center+radius<sorted[0].observed || center-radius>sorted[sorted.length-1].observed) continue;
            for (int at=lowerBound(center-radius);at<sorted.length && sorted[at].observed<=center+radius;at++) {
                Query q=sorted[at];
                if (decoy) q.decoys++; else q.targets++;
                matched++;
                Hit h=q.hit;
                if (h!=null && h.oxidations==ox && h.acetyl==ac && h.peptide.length()==end-start) {
                    if (seq.regionMatches(start,h.peptide,0,end-start)) {
                        q.same++;
                        if (h.protein.equals(id)) q.primary++;
                        if (h.alternatives.contains(id)) {
                            q.alternative++;
                            h.exactIds.add(id);
                        }
                    } else if (h.alternatives.contains(id) && isobaric(seq,start,h.peptide)) {
                        h.isobaricIds.add(id);
                    }
                }
                if (candidates!=null) {
                    double error=(q.observed-center)*100.0/mass;
                    candidates.write(q.index+"\t"+id+"\t"+(start+1)+"\t"+end+"\t"+seq.substring(start,end)
                            +"\t"+ox+"\t"+ac+"\t"+isotope+"\t"+mass/1e6+"\t"+error+"\t"
                            +choose(nMet,ox)+"\t"+(decoy?"DECOY":"TARGET")+"\n");
                }
            }
        }
    }

    private static boolean isobaric(String seq,int start,String peptide) {
        for (int i=0;i<peptide.length();i++) {
            char a=seq.charAt(start+i),b=peptide.charAt(i);
            if (a!=b && !((a=='I' || a=='L') && (b=='I' || b=='L'))) return false;
        }
        return true;
    }

    private void digest(String id,String seq) throws IOException {
        check(!seq.isEmpty(),"Empty FASTA protein "+id);
        boolean decoy=id.startsWith(profile.decoyPrefix);
        proteinCount++;
        if (decoy) decoyCount++;
        for (int j=0;j<seq.length();j++) residue(seq.charAt(j));
        for (int start=0;start<seq.length();start++) {
            boolean met=start==1 && profile.clip && seq.charAt(0)=='M';
            if (start>0 && !met && !cleaves(seq,start)) continue;
            int missed=0,nMet=0;
            long mass=WATER,base=0;
            boolean ambiguous=false;
            for (int end=start+1;end<=seq.length() && end-start<=50;end++) {
                char c=seq.charAt(end-1);
                int m=residue(c);
                mass+=m;
                base+=m-(c=='C'?57021460:0);
                if (c=='M') nMet++;
                if (m==0) ambiguous=true;
                if (end<seq.length() && !cleaves(seq,end)) continue;
                if (end-start>=7) {
                    examined++;
                    if (ambiguous) skipped++;
                    else if (!profile.residues || (base>=500_000000L && base<=5000_000000L)) {
                        if (met) clipped++;
                        int maxAc=(profile.acetyl && (start==0 || met))?1:0;
                        for (int ac=0;ac<=maxAc;ac++)
                            for (int ox=0;ox<=nMet && ox+ac<=profile.variableLimit;ox++)
                                window(id,seq,start,end,decoy,ox,ac,nMet,mass+ac*AC+ox*OX);
                    }
                }
                if (++missed>2) break;
            }
        }
    }

    private boolean cleaves(String seq,int boundary) {
        return cut(seq.charAt(boundary-1)) && (!profile.blockProline || seq.charAt(boundary)!='P');
    }

    // Reconstruct the decoy from the paired target, never from a reported peptide.
    // Philosopher v5.1.1 lib/dat/dat.go:533-546 preserves an initial M and uses
    // the full length in the middle cutoff. For odd lengths this leaves a central pair.
    static String philosopher511(String target) {
        if (!target.startsWith("M")) return new StringBuilder(target).reverse().toString();
        int n=target.length();
        char[] result=target.toCharArray();
        for (int j=1;j<n;j++) {
            int from=n-j;
            if (Math.min(j,from)<n/2) result[j]=target.charAt(from);
        }
        return new String(result);
    }

    private void register(String id,String seq,Map<String,String> paired) throws IOException {
        if (paired==null) digest(id,seq);
        else paired.put(id,seq);
    }

    void search(Path fasta,boolean rebuild) throws IOException {
        Map<String,String> paired=rebuild?new LinkedHashMap<>():null;
        if (candidates!=null)
            candidates.write("index\tprotein\tstart\tend\tpeptide\toxidations\tacetyl\tisotope\tcalculated_mass\terror_ppm\tlocalizations\tclass\n");
        Set<String> ids=new HashSet<>();
        try (var in=FollowupSupport.textReader(fasta)) {
            String line,id=null;
            StringBuilder seq=new StringBuilder();
            while ((line=in.readLine())!=null) {
                if (line.startsWith(">")) {
                    if (id!=null) register(id,seq.toString(),paired);
                    id=field(line.substring(1).split("\\s",2)[0],"FASTA identifier");
                    check(ids.add(id),"Duplicate FASTA identifier "+id);
                    seq.setLength(0);
                } else {
                    check(id!=null && !line.isBlank(),"Expected a FASTA header followed by uppercase sequence");
                    seq.append(line);
                }
            }
            check(id!=null,"Empty protein database");
            register(id,seq.toString(),paired);
        }
        if (paired!=null) {
            String prefix=profile.decoyPrefix;
            for (var entry:paired.entrySet()) {
                String name=entry.getKey();
                String sequence=entry.getValue();
                if (name.startsWith(prefix)) {
                    String target=name.substring(prefix.length());
                    check(!target.startsWith(prefix) && paired.containsKey(target),"Missing target for "+name);
                    check(new StringBuilder(sequence).reverse().toString().equals(paired.get(target)),
                            "Expected a fully reversed input decoy for "+name);
                    digest(name,philosopher511(paired.get(target)));
                } else {
                    check(paired.containsKey(prefix+name),"Missing reversed decoy for "+name);
                    digest(name,sequence);
                }
            }
        }
    }

    Map<String,Long> report(Path output,List<String> warnings) throws IOException {
        Map<String,Long> totals=new TreeMap<>();
        totals.put("queries",(long)original.size());
        totals.put("proteins",proteinCount);
        totals.put("decoy_proteins",decoyCount);
        totals.put("peptide_occurrences",examined);
        totals.put("clipped_occurrences",clipped);
        totals.put("ambiguous_occurrences_skipped",skipped);
        totals.put("eligible_mass_groups",eligible);
        totals.put("candidate_matches",matched);
        if (skipped>0) warnings.add("WARNING. Skipped "+skipped+" peptide occurrences containing X, Z or B. Review the FASTA.");
        if (decoyCount==0 || proteinCount==decoyCount)
            warnings.add("WARNING. Only one database class was found. Check the decoy prefix and the FASTA.");
        long withCandidates=0,missing=0,different=0,delta=0,outside=0,unmapped=0,equivalent=0;
        boolean xml=original.get(0).hit!=null;
        try (var out=Files.newBufferedWriter(output.resolve("matches.tsv"))) {
            out.write("index\tspectrum\tcharge\tobserved_mass\ttarget_candidates\tdecoy_candidates");
            if (xml) out.write("\tuncalibrated_mass\thit_rank\tpeptide\tprotein\treported_mass\tmassdiff\tcalculated_mass"
                    +"\tisotope\terror_ppm\tsame_peptide\tprimary_protein\talternative_proteins\toxidations\tacetyl"
                    +"\tmissed_cleavages\tnum_matched_ions\thyperscore\tnextscore\texpect\treported_minus_calculated_da"
                    +"\tmassdiff_residual_da\talternative_ids\tisobaric_alternative_ids\tresult");
            out.newLine();
            for (Query q:original) {
                if (q.targets+q.decoys>0) withCandidates++;
                double obs=q.observed/1e10;
                out.write(q.index+"\t"+q.spectrum+"\t"+q.charge+"\t"+obs+"\t"+q.targets+"\t"+q.decoys);
                if (xml) {
                    Hit h=q.hit;
                    long diff=q.observed-h.calculated*10000L;
                    int isotope=profile.isotopes[0];
                    for (int k:profile.isotopes)
                        if (Math.abs(diff-k*ISOTOPE)<Math.abs(diff-isotope*ISOTOPE)) isotope=k;
                    long residual=diff-isotope*ISOTOPE;
                    double calc=h.calculated/1e6;
                    double ppm=residual*100.0/h.calculated;
                    double discrepancy=obs-h.reported-h.massdiff;
                    if (Math.abs(discrepancy)>0.001 || Math.abs(calc-h.reported)>0.001) delta++;
                    boolean beyond=Math.abs(residual)>h.calculated*profile.hundredths/10000L;
                    if (beyond) outside++;
                    if (q.same==0) missing++;
                    else if (q.primary==0) different++;
                    h.isobaricIds.removeAll(h.exactIds);
                    unmapped+=h.alternatives.size()-h.exactIds.size()-h.isobaricIds.size();
                    equivalent+=h.isobaricIds.size();
                    String result=beyond?"OUTSIDE_WINDOW":q.same==0?"NO_PEPTIDE":q.primary==0?"OTHER_PROTEIN":"PRIMARY";
                    out.write("\t"+q.uncalibrated+"\t1\t"+h.peptide+"\t"+h.protein+"\t"+h.reported+"\t"+h.massdiff
                            +"\t"+calc+"\t"+isotope+"\t"+ppm+"\t"+q.same+"\t"+q.primary+"\t"+q.alternative
                            +"\t"+h.oxidations+"\t"+h.acetyl+"\t"+h.missed+"\t"+h.matched
                            +"\t"+h.scores.get("hyperscore")+"\t"+h.scores.get("nextscore")+"\t"+h.scores.get("expect")
                            +"\t"+(h.reported-calc)+"\t"+discrepancy+"\t"+h.exactIds.size()+"\t"+h.isobaricIds.size()+"\t"+result);
                }
                out.newLine();
            }
        }
        totals.put("queries_with_candidates",withCandidates);
        if (xml) {
            totals.put("isobaric_only_alternative_ids",equivalent);
            totals.put("unmatched_alternative_ids",unmapped);
            if (equivalent+unmapped>0) warnings.add("WARNING. "+equivalent+" alternative IDs match only after I/L equivalence and "+
                    unmapped+" remain unmatched. These are not counted as exact peptide assignments.");
            totals.put("no_matching_peptide",missing);
            totals.put("different_protein_only",different);
            totals.put("primary_recovered",(long)original.size()-missing-different);
            totals.put("outside_mass_window",outside);
            totals.put("mass_discrepancy_over_0.001_da",delta);
            if (missing+different>0) warnings.add("WARNING. "+missing+" hits lack their peptide and "+different+
                    " more lack the primary protein. Check the supplied database, search profile and result column.");
            if (delta+outside>0) warnings.add("WARNING. Inspect summary.tsv for mass discrepancies and out-of-window hits.");
        }
        return totals;
    }
}
