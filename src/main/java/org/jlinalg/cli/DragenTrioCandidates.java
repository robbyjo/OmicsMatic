/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.LineIteratorImpl;
import htsjdk.tribble.readers.SynchronousLineReader;
import htsjdk.variant.vcf.VCFCodec;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFHeaderLineCount;
import java.io.BufferedInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** Reviews the original small-variant DN and DQ annotations for one specified trio. */
final class DragenTrioCandidates {
    private DragenTrioCandidates() {}
    private static final Set<String> OPTIONS = Set.of("input","out","child","mother","father","profile",
            "qual-rule","maf-info","absent-info","parent-ab","parent-ft");
    private static final String HELP = """
            dragen trio-candidates --input JOINT.vcf[.gz] --child ID --mother ID --father ID
                  --profile p208|p222 --out NEW [--maf-info INFO_ID] [--absent-info INFO_ID]
                  [--qual-rule at-least|greater-than|equal] [--parent-ab allele|all-alt]
                  [--parent-ft require-pass|site-if-missing]
            Reads the child's original small-variant DN/DQ. Screen: PASS, child DN=DeNovo, DQ>2,
            QUAL threshold 30, all GQ>=20 and DP>=10, diploid reference parents with passing FT and
            parental ALT read fraction <0.05. --maf-info specifies an allele-specific population frequency;
            --absent-info specifies externally verified absence (Number=A, integer 0/1). Population
            cutoffs are <0.001 (p208) and <0.005 (p222). Without frequency evidence, qualifying rows
            remain in trio-qc.tsv. audit.tsv lists every sequence ALT. candidates.tsv requires QC and rarity.
            """;
    private static final String HEADER = "record\tchrom\tpos\tid\tref\talt_index\talt\tfilter\tqual\tchild_gt"
            + "\tchild_dn\tchild_dq\tchild_gq\tchild_dp\tmother_gt\tmother_gq\tmother_dp\tmother_ft\tmother_ad"
            + "\tfather_gt\tfather_gq\tfather_dp\tfather_ft\tfather_ad\tpopulation_maf\tverified_absent"
            + "\ttrio_qc\tfrequency_status\tdecision\tfailed_checks\tunassessed_checks\n";
    private static final Pattern BASES = Pattern.compile("[ACGTNacgtn]+");
    private record Settings(String profile, BigDecimal mafLimit, String qual, String mafInfo, String absentInfo,
                            boolean allAlt, boolean siteFt, List<String> ids) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,OPTIONS);
            var ids = List.of(FollowupSupport.required(opts,"child"),FollowupSupport.required(opts,"mother"),
                    FollowupSupport.required(opts,"father"));
            if (new HashSet<>(ids).size()!=3) throw new IllegalArgumentException("The three sample IDs must differ");
            String profile = choice(opts,"profile",FollowupSupport.required(opts,"profile"),"p208","p222");
            var s = new Settings(profile,new BigDecimal(profile.equals("p208") ? "0.001" : "0.005"),
                    choice(opts,"qual-rule","at-least","at-least","greater-than","equal"),opts.get("maf-info"),opts.get("absent-info"),
                    choice(opts,"parent-ab","allele","allele","all-alt").equals("all-alt"),
                    choice(opts,"parent-ft","require-pass","require-pass","site-if-missing").equals("site-if-missing"),ids);
            if (s.mafInfo()!=null && s.mafInfo().equals(s.absentInfo()))
                throw new IllegalArgumentException("Select distinct INFO keys for frequency and absence");
            Path input = Path.of(FollowupSupport.required(opts,"input"));
            return VariantScoreAnalysis.execute("DRAGEN","trio-candidates",opts,out,err,
                    (dir,manifest,warnings)->review(input,s,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See dragen trio-candidates --help.");
            return 2;
        }
    }

    private static String choice(Map<String,String> opts, String name, String fallback, String... allowed) {
        String s=opts.getOrDefault(name,fallback);
        if (!Arrays.asList(allowed).contains(s))
            throw new IllegalArgumentException("Choose --" + name + " from " + String.join(", ",allowed));
        return s;
    }

    private static InputStream open(Path path) throws IOException {
        var stream=new BufferedInputStream(Files.newInputStream(path));
        try {
            stream.mark(2);
            boolean gz=stream.read()==31 && stream.read()==139;
            stream.reset();
            return gz ? new GZIPInputStream(stream) : stream;
        } catch (IOException e) { stream.close(); throw e; }
    }

    private static void checkInfo(VCFHeader header, String key, String type) {
        if (key==null) return;
        var meta=header.getInfoHeaderLine(key);
        if (meta==null || meta.getCountType()!=VCFHeaderLineCount.A || !meta.getType().name().equals(type))
            throw new IllegalArgumentException("INFO/" + key + " must be declared Number=A,Type=" + type);
    }


    private static boolean missing(String value) { return value.equals(".") || value.isEmpty(); }

    private static BigDecimal decimal(String value, String name) {
        if (missing(value)) return null;
        try {
            var number = new BigDecimal(value);
            if (number.signum() < 0) throw new IllegalArgumentException(name + " cannot be negative");
            return number;
        } catch (NumberFormatException ex) { throw new IllegalArgumentException("Invalid " + name + ": " + value); }
    }

    private static int integer(String value, String name) {
        try {
            int number = Integer.parseInt(value);
            if (number >= 0) return number;
        } catch (NumberFormatException ignored) { }
        throw new IllegalArgumentException("Invalid nonnegative integer in " + name + ": " + value);
    }

    private record Call(Map<String,Integer> keys, String[] values, int[] gt) {
        String get(String field) { return getField(keys,values,field); }
        static String getField(Map<String,Integer> keys, String[] values, String field) {
            Integer index = keys.get(field);
            return index == null || index >= values.length || values[index].isEmpty() ? "." : values[index];
        }
        static Call parse(Map<String,Integer> keys,String sample,int alts) {
            var values = sample.split(":",-1);
            if (values.length > keys.size()) throw new IllegalArgumentException("Sample has more fields than FORMAT");
            var alleles = getField(keys,values,"GT").split("[/|]",-1);
            var gt = new int[alleles.length];
            for (int i=0;i<gt.length;i++) {
                gt[i] = missing(alleles[i]) ? -1 : integer(alleles[i],"GT");
                if (gt[i]>alts) throw new IllegalArgumentException("GT allele index exceeds ALT count");
            }
            return new Call(keys,values,gt);
        }
        Boolean contains(int index) {
            boolean unknown = false;
            for (int a:gt) { if (a==index) return true; if (a<0) unknown=true; }
            return unknown ? null : Boolean.FALSE;
        }
        Boolean diploidReference() {
            for (int a:gt) if (a>0) return false;
            for (int a:gt) if (a<0) return null;
            return gt.length==2;
        }
        boolean complete() { return Arrays.stream(gt).noneMatch(a -> a<0); }
        boolean ambiguous() { return Arrays.stream(gt).filter(a -> a>0).distinct().count()>1; }
        Boolean lowAltBalance(int index,int alts,boolean allAlt) {
            String ad=get("AD");
            if (missing(ad)) return null;
            String[] counts=ad.split(",",-1);
            if (counts.length!=alts+1) throw new IllegalArgumentException("FORMAT/AD count must match REF and ALT");
            long total=0, alt=0;
            boolean incomplete=false;
            for (int i=0;i<counts.length;i++) {
                if (missing(counts[i])) { incomplete=true; continue; }
                int n=integer(counts[i],"AD");
                total+=n;
                if (i==index || (allAlt && i>0)) alt+=n;
            }
            if (incomplete || total==0) return null;
            return BigDecimal.valueOf(alt).multiply(BigDecimal.valueOf(20)).compareTo(BigDecimal.valueOf(total))<0;
        }
    }

    private static final class Checks {
        final List<String> failed=new ArrayList<>(), unknown=new ArrayList<>();
        void test(String name, Boolean ok) {
            if (ok==null) unknown.add(name);
            else if (!ok) failed.add(name);
        }
        String status() { return !failed.isEmpty() ? "FAIL" : unknown.isEmpty() ? "PASS" : "UNASSESSED"; }
        static String list(List<String> reasons) { return reasons.isEmpty() ? "." : String.join(",",reasons); }
    }

    private static Boolean pass(String value) { return missing(value) ? null : Boolean.valueOf(value.equals("PASS")); }

    private static void depthAndQuality(Checks c,Call call,String id) {
        String dp = call.get("DP"), gq = call.get("GQ");
        c.test(id+"_dp",missing(dp) ? null : Boolean.valueOf(integer(dp,"DP")>=10));
        c.test(id+"_gq",missing(gq) ? null : Boolean.valueOf(integer(gq,"GQ")>=20));
    }

    private static void parent(Checks c,Call call,String id,int index,int alts,String filter,Settings s) {
        depthAndQuality(c,call,id);
        c.test(id+"_gt",call.diploidReference());
        String ft=call.get("FT");
        c.test(id+"_ft",pass(s.siteFt() && missing(ft) ? filter : ft));
        c.test(id+"_ab",call.lowAltBalance(index,alts,s.allAlt()));
    }

    private static Checks inspect(String[] site,Call child,Call mother,Call father,int index,int alts,Settings s) {
        Checks c=new Checks();
        c.test("site_filter",pass(site[6]));
        var qual=decimal(site[5],"QUAL");
        if (qual==null) c.test("qual",null);
        else {
            int cmp=qual.compareTo(BigDecimal.valueOf(30));
            c.test("qual",switch (s.qual()) { case "equal" -> cmp==0; case "greater-than" -> cmp>0; default -> cmp>=0; });
        }
        depthAndQuality(c,child,"child");
        c.test("child_alt",child.contains(index));
        if (!child.complete()) c.test("child_gt_complete",null);
        if (child.ambiguous()) c.test("dn_allele_assignment",null);
        String dn=child.get("DN");
        c.test("child_dn",missing(dn) ? null : Boolean.valueOf(dn.equals("DeNovo")));
        var dq=decimal(child.get("DQ"),"DQ");
        c.test("child_dq",dq==null ? null : Boolean.valueOf(dq.compareTo(BigDecimal.valueOf(2))>0));
        parent(c,mother,"mother",index,alts,site[6],s);
        parent(c,father,"father",index,alts,site[6],s);
        return c;
    }

    private static String[] info(String field,String key,int n) {
        String[] values=new String[n];
        Arrays.fill(values,".");
        if (key==null) return values;
        boolean found=false;
        for (String entry:field.split(";",-1)) {
            if (entry.equals(key)) throw new IllegalArgumentException("Missing INFO/"+key+" value");
            if (!entry.startsWith(key+"=")) continue;
            if (found) throw new IllegalArgumentException("Duplicate INFO/"+key);
            found=true;
            String raw=entry.substring(key.length()+1);
            if (missing(raw)) continue;
            values=raw.split(",",-1);
            if (values.length!=n) throw new IllegalArgumentException("INFO/"+key+" count must match ALT");
        }
        return values;
    }

    private static String frequency(String maf,String absent,Settings s) {
        var af=decimal(maf,"population frequency");
        if (af!=null && af.compareTo(BigDecimal.ONE)>0) throw new IllegalArgumentException("Population frequency exceeds one");
        if (!missing(absent) && !Set.of("0","1").contains(absent)) throw new IllegalArgumentException("Absence flag must be 0, 1 or missing");
        if (absent.equals("1")) {
            if (af!=null && af.signum()!=0) throw new IllegalArgumentException("Verified absence conflicts with positive population frequency");
            return "VERIFIED_ABSENT";
        }
        return af==null ? "UNKNOWN" : af.compareTo(s.mafLimit())<0 ? "RARE" : "COMMON";
    }

    private static void review(Path input,Settings s,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String inputHash=FollowupSupport.hash(input);
        long records=0,excludedAlts=0,sequenceAlts=0,trioPass=0,candidates=0,unknownFrequency=0,unassessed=0;
        try (var stream=open(input); var lines=new LineIteratorImpl(new SynchronousLineReader(stream));
             var audit=Files.newBufferedWriter(dir.resolve("audit.tsv"));
             var qc=Files.newBufferedWriter(dir.resolve("trio-qc.tsv"));
             var eligible=Files.newBufferedWriter(dir.resolve("candidates.tsv"))) {
            var header=(VCFHeader)new VCFCodec().readActualHeader(lines);
            var samples=header.getGenotypeSamples();
            int[] columns=new int[3];
            for (int i=0;i<3;i++) {
                int j=samples.indexOf(s.ids().get(i));
                if (j<0) throw new IllegalArgumentException("Sample missing in VCF: "+s.ids().get(i));
                columns[i]=9+j;
            }
            checkInfo(header,s.mafInfo(),"Float");
            checkInfo(header,s.absentInfo(),"Integer");
            audit.write(HEADER); qc.write(HEADER); eligible.write(HEADER);
            while (lines.hasNext()) {
                String[] f=lines.next().split("\t",-1);
                records++;
                if (f.length!=samples.size()+9) throw new IllegalArgumentException("Incorrect VCF column count at record "+records);
                if (integer(f[1],"POS")==0) throw new IllegalArgumentException("POS must be positive");
                String[] alts=f[4].split(",",-1);
                var keys=new HashMap<String,Integer>();
                for (String key:f[8].split(":",-1))
                    if (keys.put(key,keys.size())!=null) throw new IllegalArgumentException("Duplicate FORMAT/"+key);
                Call child=Call.parse(keys,f[columns[0]],alts.length);
                Call mother=Call.parse(keys,f[columns[1]],alts.length);
                Call father=Call.parse(keys,f[columns[2]],alts.length);
                var maf=info(f[7],s.mafInfo(),alts.length);
                var absent=info(f[7],s.absentInfo(),alts.length);
                for (int i=0;i<alts.length;i++) {
                    if (!BASES.matcher(f[3]).matches() || !BASES.matcher(alts[i]).matches()) { excludedAlts++; continue; }
                    sequenceAlts++;
                    var checks=inspect(f,child,mother,father,i+1,alts.length,s);
                    String rarity=frequency(maf[i],absent[i],s);
                    String status=checks.status();
                    String decision=switch(status) {
                        case "FAIL" -> "QC_FAILED";
                        case "UNASSESSED" -> "QC_UNASSESSED";
                        default -> switch(rarity) {
                            case "COMMON" -> "FREQUENCY_EXCLUDED";
                            case "UNKNOWN" -> "FREQUENCY_UNASSESSED";
                            default -> "CANDIDATE";
                        };
                    };
                    String row=String.join("\t",Long.toString(records),f[0],f[1],f[2],f[3],Integer.toString(i+1),
                            alts[i],f[6],f[5],child.get("GT"),child.get("DN"),child.get("DQ"),child.get("GQ"),child.get("DP"),
                            mother.get("GT"),mother.get("GQ"),mother.get("DP"),mother.get("FT"),mother.get("AD"),
                            father.get("GT"),father.get("GQ"),father.get("DP"),father.get("FT"),father.get("AD"),
                            maf[i],absent[i],status,rarity,decision,Checks.list(checks.failed),Checks.list(checks.unknown))+"\n";
                    audit.write(row);
                    if (status.equals("PASS")) { trioPass++; qc.write(row); }
                    if (decision.equals("CANDIDATE")) { candidates++; eligible.write(row); }
                    if (decision.equals("FREQUENCY_UNASSESSED")) unknownFrequency++;
                    if (status.equals("UNASSESSED")) unassessed++;
                }
            }
        }
        if (!inputHash.equals(FollowupSupport.hash(input))) throw new IOException("Input changed during review");
        manifest.put("input_sha256",inputHash);
        manifest.put("trio_child_mother_father",s.ids());
        manifest.put("profile",s.profile());
        manifest.put("quality_30_rule",s.qual());
        manifest.put("parent_ab_rule",s.allAlt() ? "all-alt" : "allele");
        manifest.put("parent_ft_rule",s.siteFt() ? "site-if-missing" : "require-pass");
        manifest.put("population_frequency_cutoff_exclusive",s.mafLimit().toPlainString());
        manifest.put("population_frequency_info",Objects.toString(s.mafInfo(),"."));
        manifest.put("population_absence_info",Objects.toString(s.absentInfo(),"."));
        manifest.put("vcf_records",records);
        manifest.put("sequence_alts",sequenceAlts);
        manifest.put("excluded_nonsequence_alts",excludedAlts);
        manifest.put("qc_unassessed",unassessed);
        manifest.put("qc_passing",trioPass);
        manifest.put("qc_pass_frequency_unassessed",unknownFrequency);
        manifest.put("candidates",candidates);
        if (excludedAlts>0) warnings.add("Skipped "+excludedAlts+" nonsequence ALT entries. Inspect the original VCF for symbolic records and breakends.");
        if (unassessed>0) warnings.add("QC is unassessed for "+unassessed+" alleles. See unassessed_checks in audit.tsv and supply complete family annotations.");
        if (unknownFrequency>0) warnings.add("Population evidence is missing for "+unknownFrequency+" QC-passing alleles. Supply the paper-matched population INFO annotations to evaluate rarity.");
    }
}
