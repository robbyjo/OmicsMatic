/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Study-specific RICOPILI screening for one autosomal case-control genotyping wave. */
final class RicopiliCli {
    private RicopiliCli() {}

    private record Id(String fid, String iid) {}
    private record Person(Id id, int sex, int group, String line) {}
    private static final byte[] HEADER = {0x6c, 0x1b, 1};

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    ricopili ipsych --bfile PREFIX [--sexcheck PLINK.sexcheck] [--sex-action flag|exclude] --out NEW
                    Native two-pass pre-imputation QC for one autosomal PLINK BED/BIM/FAM wave.
                    Use founders with phenotype 1 control or 2 case. Supply matching PLINK sex checks to flag
                    discordance (default) or explicitly exclude it. Without them this check is skipped.
                    See docs/literature/ricopili.md for the iPSYCH thresholds and differences from RICOPILI defaults.
                    Check WARNINGS.md. SKIP3 missing data. FAIL2 invalid or unanalyzable wave.""");
            return 0;
        }
        try {
            if (!args[0].equals("ipsych")) throw new IllegalArgumentException("Select ipsych");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("bfile","sexcheck","sex-action","out"));
            return VariantScoreAnalysis.execute("ricopili","ipsych",options,out,err,
                    (dir, manifest, warnings) -> analyze(options,dir,manifest,warnings));
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See ricopili --help.");
            return 2;
        }
    }

    private static List<Person> people(Path fam) throws IOException {
        var result = new ArrayList<Person>();
        var seen = new HashSet<Id>();
        try (var r = Files.newBufferedReader(fam)) {
            for (String line; (line=r.readLine())!=null;) {
                String[] f=line.strip().split("\\s+");
                if (f.length!=6 || !f[2].equals("0") || !f[3].equals("0") ||
                        !Set.of("0","1","2").contains(f[4]) || !Set.of("1","2").contains(f[5]) || f[1].equals("0"))
                    throw new IOException("FAM row "+(result.size()+1)+" needs six fields, founders, sex 0/1/2 and phenotype 1/2");
                var id=new Id(f[0],f[1]);
                if (!seen.add(id)) throw new IOException("Duplicate FID/IID at FAM row "+(result.size()+1));
                result.add(new Person(id,Integer.parseInt(f[4]),Integer.parseInt(f[5])-1,line));
            }
        }
        if (result.isEmpty()) throw new IOException("No samples");
        return result;
    }

    private static Map<Id,Double> sexChecks(List<Person> people, Pin source) throws IOException {
        Map<Id,Double> checks = new HashMap<>();
        if (source==null) return checks;
        var expected=new HashMap<Id,Integer>();
        for (var p:people) expected.put(p.id,p.sex);
        try (var r=Files.newBufferedReader(source.path())) {
            String[] h=r.readLine().strip().split("\\s+");
            if (!Arrays.equals(h,new String[]{"FID","IID","PEDSEX","SNPSEX","STATUS","F"}))
                throw new IOException("Use the standard six-column PLINK 1 --check-sex report");
            for (String line; (line=r.readLine())!=null;) {
                String[] x=line.strip().split("\\s+");
                if (x.length!=6) throw new IOException("Invalid sexcheck record");
                Id id=new Id(x[0],x[1]);
                if (!Objects.equals(expected.remove(id),Integer.valueOf(x[2])))
                    throw new IOException("Mismatched pedigree sex, repeated or unexpected FID/IID in sexcheck");
                checks.put(id,number(x[5],"sexcheck F"));
            }
        }
        if (!expected.isEmpty()) throw new IOException("Missing individuals in sexcheck");
        return checks;
    }

    private static String sexStatus(int sex, Double f) {
        if (f==null) return "skipped";
        if (sex==0) return "unknown";
        if (sex==1) return f<.5 ? "discordant" : f<.8 ? "ambiguous" : "consistent";
        return f>.5 ? "discordant" : f>.2 ? "ambiguous" : "consistent";
    }

    private static DataInputStream bed(Path path) throws IOException {
        var in=new DataInputStream(new BufferedInputStream(Files.newInputStream(path)));
        try {
            if (!Arrays.equals(in.readNBytes(3),HEADER)) throw new IOException("Use SNP-major PLINK BED");
            return in;
        } catch (IOException e) {
            in.close();
            throw e;
        }
    }

    private static int code(byte[] row, int i) {
        return (row[i>>2] >> (2*(i&3))) & 3;
    }

    private static void read(DataInputStream in, byte[] row, int n) throws IOException {
        try {
            in.readFully(row);
        } catch (EOFException e) { throw new IOException("BED shorter than BIM/FAM dimensions"); }
        if (n%4!=0 && (row[row.length-1] & 255) >> (2*(n%4)) != 0)
            throw new IOException("Nonzero BED padding, check FAM size");
    }

    private static final class PersonStats {
        int missing, observed;
        double expected;
        void add(int genotype, double het) {
            if (genotype==1) missing++;
            else {
                if (genotype==2) observed++;
                expected+=het;
            }
        }
    }

    private static int firstPass(Path bim, Path binary, PersonStats[] samples) throws IOException {
        var ids=new HashSet<String>();
        int markers=0;
        int n=samples.length;
        byte[] row=new byte[(n+3)/4];
        try (var info=Files.newBufferedReader(bim); var in=bed(binary)) {
            for (String line; (line=info.readLine())!=null;) {
                String[] f=line.strip().split("\\s+");
                if (f.length!=6 || positive(f[0],"autosome")>22 || !f[4].matches("[ACGT]") ||
                        !f[5].matches("[ACGT]") || f[4].equals(f[5]) || f[1].equals(".") || !ids.add(f[1]))
                    throw new IOException("BIM row "+(ids.size()+1)+" needs autosomal biallelic SNPs and unique IDs");
                positive(f[3],"BIM position");
                number(f[2],"BIM genetic distance");
                read(in,row,n);
                int missing=0, copies=0;
                for (int i=0;i<n;i++) {
                    int g=code(row,i);
                    if (g==1) missing++;
                    if (g>=2) copies+=g-1;
                }
                if (20L*missing>n) continue;
                markers++;
                double p=copies/(2.0*(n-missing));
                double het=2*p*(1-p);
                for (int i=0;i<n;i++) samples[i].add(code(row,i),het);
            }
            if (in.read()!=-1) throw new IOException("BED longer than BIM/FAM dimensions");
        }
        if (markers==0) throw new IOException("No markers passed the initial 95% call-rate filter");
        return markers;
    }

    private static int[][] screenPeople(List<Person> persons, PersonStats[] stats, int markers,
                                       Map<Id,Double> sex, boolean exclude, Path out, List<String> warnings) throws IOException {
        int[][] kept=new int[2][persons.size()];
        int[] counts=new int[2];
        int discordant=0, uncertain=0, unknownHet=0;
        try (var r=output(out,"samples.tsv","fid","iid","missing","call_rate","fhet","x_f","sex_check","decision");
             var fam=Files.newBufferedWriter(out.resolve("qc.fam"))) {
            for (int i=0;i<persons.size();i++) {
                var p=persons.get(i);
                var v=stats[i];
                Double x=sex.get(p.id);
                String status=sexStatus(p.sex,x);
                var failures=new StringJoiner(",");
                if (20L*v.missing>markers) failures.add("sample_missing");
                double f=v.expected==0 ? Double.NaN : 1-v.observed/v.expected;
                if (!Double.isFinite(f)) { unknownHet++; failures.add("undefined_fhet"); }
                else if (Math.abs(f)>.2+1e-12) failures.add("fhet");
                if (status.equals("discordant")) {
                    discordant++;
                    if (exclude) failures.add("sex");
                } else if (status.equals("unknown") || status.equals("ambiguous")) uncertain++;
                if (failures.length()==0) {
                    kept[p.group][counts[p.group]++]=i;
                    fam.write(p.line);
                    fam.newLine();
                }
                r.printRecord(p.id.fid,p.id.iid,v.missing,(markers-v.missing)/(double)markers,
                        Double.isFinite(f) ? f : "NA",x==null ? "NA" : x,status,decision(failures));
            }
        }
        if (unknownHet>0) warnings.add("Excluded "+unknownHet+" individuals lacking informative FHET. Check genotype variation.");
        if (discordant+uncertain>0)
            warnings.add("Review samples.tsv. "+discordant+" sex discrepancies "+(exclude ? "excluded" : "flagged only")+
                    ", "+uncertain+" ambiguous or unknown. Confirm before using the filtered dataset.");
        for (int g=0;g<2;g++) {
            if (counts[g]==0) throw new IOException("QC must retain both cases and controls. Check phenotype coding and FHET");
            kept[g]=Arrays.copyOf(kept[g],counts[g]);
        }
        return kept;
    }

    private static String decision(StringJoiner failures) {
        return failures.length()==0 ? "keep" : failures.toString();
    }

    private static double hwe(int[] counts) {
        return org.jlinalg.genetics.HardyWeinberg.exactStrict(counts[0],counts[2],counts[3]);
    }

    private static int secondPass(Path bim, Path binary, int n, int[][] kept, Path out) throws IOException {
        int controls=kept[0].length, cases=kept[1].length, total=controls+cases;
        byte[] row=new byte[(n+3)/4];
        byte[] result=new byte[(total+3)/4];
        int[] map=new int[n];
        Arrays.fill(map,-1);
        for (int g=0;g<2;g++) for (int i:kept[g]) map[i]=g;
        int retained=0;
        try (var info=Files.newBufferedReader(bim); var in=bed(binary);
             var report=output(out,"variants.tsv","snp","initial_call_rate","call_rate","missing_cases","missing_controls",
                     "abs_difference","maf","hwe_cases","hwe_controls","decision");
             var filtered=Files.newBufferedWriter(out.resolve("qc.bim"));
             var packed=new BufferedOutputStream(Files.newOutputStream(out.resolve("qc.bed")))) {
            packed.write(HEADER);
            for (String line; (line=info.readLine())!=null;) {
                String snp=line.strip().split("\\s+",3)[1];
                read(in,row,n);
                int missing=0, j=0;
                int[][] count=new int[2][4];
                Arrays.fill(result,(byte)0);
                for (int i=0;i<n;i++) {
                    int g=code(row,i);
                    if (g==1) missing++;
                    if (map[i]<0) continue;
                    count[map[i]][g]++;
                    result[j>>2] |= (byte)(g << (2*(j&3)));
                    j++;
                }
                double initial=(n-missing)/(double)n;
                if (20L*missing>n) {
                    report.printRecord(snp,initial,"NA","NA","NA","NA","NA","NA","NA","pre_missing");
                    continue;
                }
                int mc=count[1][1], mu=count[0][1], called=total-mc-mu;
                double diff=Math.abs((long)mc*controls-(long)mu*cases)/(double)((long)cases*controls);
                var failures=new StringJoiner(",");
                if (50L*(mc+mu)>total) failures.add("marker_missing");
                if (diff>.02) failures.add("missing_difference");
                if (failures.length()!=0) {
                    report.printRecord(snp,initial,called/(double)total,mc/(double)cases,mu/(double)controls,diff,
                            "NA","NA","NA",decision(failures));
                    continue;
                }
                long copies=count[0][2]+count[1][2]+2L*(count[0][3]+count[1][3]);
                long minor=Math.min(copies,2L*called-copies);
                if (50L*minor<called) failures.add("maf");
                double u=hwe(count[0]), a=hwe(count[1]);
                if (!Double.isFinite(u) || !Double.isFinite(a)) throw new IOException("Unreportable HWE for "+snp);
                if (u<1e-6) failures.add("hwe_controls");
                if (a<1e-10) failures.add("hwe_cases");
                report.printRecord(snp,initial,called/(double)total,mc/(double)cases,mu/(double)controls,diff,
                        minor/(2.0*called),a,u,decision(failures));
                if (failures.length()==0) {
                    retained++;
                    packed.write(result);
                    filtered.write(line);
                    filtered.newLine();
                }
            }
        }
        if (retained==0) throw new IOException("No markers passed final QC. Review sample labels and genotype calls");
        return retained;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        String action=opts.getOrDefault("sex-action","flag");
        if (!Set.of("flag","exclude").contains(action)) throw new IOException("Select --sex-action flag or exclude");
        String prefix=FollowupSupport.required(opts,"bfile");
        var pins=new LinkedHashMap<String,Pin>();
        for (String ext:List.of("fam","bim","bed"))
            pins.put(ext,Pin.read(Path.of(prefix+"."+ext).toAbsolutePath().normalize()));
        if (opts.containsKey("sexcheck")) pins.put("sexcheck",input(opts,"sexcheck"));
        else if (opts.containsKey("sex-action")) throw new VariantScoreAnalysis.Unavailable("Supply --sexcheck for --sex-action");
        else warnings.add("Sex consistency check skipped. Supply a matching PLINK 1 --sexcheck report from X markers for this wave.");
        var persons=people(pins.get("fam").path());
        var sex=sexChecks(persons,pins.get("sexcheck"));
        PersonStats[] stats=new PersonStats[persons.size()];
        Arrays.setAll(stats,i -> new PersonStats());
        Path bim=pins.get("bim").path(), bed=pins.get("bed").path();
        int initial=firstPass(bim,bed,stats);
        int[][] keep=screenPeople(persons,stats,initial,sex,action.equals("exclude"),dir,warnings);
        int finalCount=secondPass(bim,bed,persons.size(),keep,dir);
        for (var e:pins.entrySet()) {
            e.getValue().check();
            manifest.put(e.getKey()+"_sha256",e.getValue().sha256());
        }
        manifest.put("profile","iPSYCH, Als et al. 2023");
        manifest.put("sex_action",sex.isEmpty() ? "skipped" : action);
        manifest.put("initial_pass_variants",initial);
        manifest.put("retained_variants",finalCount);
        manifest.put("retained_controls",keep[0].length);
        manifest.put("retained_cases",keep[1].length);
    }
}
