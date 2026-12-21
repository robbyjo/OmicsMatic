/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R048 RapidoPGS_PLINK.R, including the all-common-column inner join. */
final class RapidoPlink {
    private RapidoPlink() {}
    private static final List<String> OUTPUT = List.of("SNPID","CHR","BP","REF","ALT","BETA","ALT_FREQ","SE","P");
    private static final List<String> PLINK = List.of("SNP","CHR","BP","A2","A1","BETA","MAF","SE","P");
    private static final Set<String> NUMERIC = Set.of("CHR","BP","OR","MAF","BETA","SE","P","T","R2",
            "NMISS","NCHROBS","F_A","F_U","CHISQ","N");
    private static final String[] USED = new String[0];

    record Data(boolean binary, List<String> columns, List<String[]> rows) {}

    static Data read(Map<String,String> opts, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var assoc=input(opts,"assoc");
        var freq=input(opts,"freq");
        manifest.put("assoc_sha256",assoc.sha256());
        manifest.put("freq_sha256",freq.sha256());
        try (var a=FollowupSupport.textReader(assoc.path()); var f=FollowupSupport.textReader(freq.path())) {
            var left=new Table(a,"--assoc",List.of("CHR","SNP","BP","SE","P"));
            var right=new Table(f,"--freq",List.of("CHR","SNP","A1","A2","MAF"));
            boolean binary=left.names.contains("OR");
            if (!binary && !left.names.contains("BETA"))
                throw new IOException("--assoc requires BETA for quantitative traits or OR for case-control traits");
            int or=left.names.indexOf("OR");
            int beta=left.names.indexOf("BETA");
            if (binary && beta<0) {
                beta=left.names.size();
                left.names.add("BETA");
            }
            var keys=new ArrayList<>(left.names);
            keys.retainAll(right.names);
            manifest.put("plink_join_columns",keys);
            manifest.put("plink_trait",binary?"cc":"quant");
            // SNP IDs must also be unique for the subsequent headerless PLINK --score file.
            // Index one side. Drop each matched frequency record as the association file streams by.
            var index=new HashMap<String,String[]>();
            int ref=right.names.indexOf("A2"),alt=right.names.indexOf("A1"),maf=right.names.indexOf("MAF");
            int[] li=new int[keys.size()],ri=new int[keys.size()];
            for (int i=0;i<keys.size();i++) {
                li[i]=left.names.indexOf(keys.get(i));
                ri[i]=right.names.indexOf(keys.get(i));
            }
            boolean[] keep=new boolean[right.names.size()];
            keep[ref]=keep[alt]=keep[maf]=true;
            for (int i:ri) keep[i]=true;
            for (String[] r;(r=right.next())!=null;) {
                for (int i=0;i<keep.length;i++) if (!keep[i]) r[i]=null;
                r[alt]=allele(r[alt]);
                r[ref]=allele(r[ref]);
                if (index.put(r[right.snp],r)!=null) throw right.duplicate(r[right.snp]);
            }
            int nFreq=index.size();
            int chr=left.names.indexOf("CHR"),bp=left.names.indexOf("BP");
            int se=left.names.indexOf("SE"),p=left.names.indexOf("P");
            var rows=new ArrayList<String[]>();
            // Only the shared columns preceding SNP can break ties before the unique ID.
            int prefix=keys.indexOf("SNP");
            var fields=new ArrayList<>(PLINK);
            int[] sort=new int[prefix+1];
            for (int i=0;i<=prefix;i++) {
                String name=keys.get(i);
                if (!fields.contains(name)) fields.add(name);
                sort[i]=fields.indexOf(name);
            }
            int onlyLeft=0, conflicts=0;
            var mismatches=new LinkedHashMap<String,Integer>();
            for (String[] r;(r=left.next())!=null;) {
                String id=r[left.snp];
                String[] q=index.put(id,USED);
                if (q==USED) throw left.duplicate(id);
                if (q==null) {
                    onlyLeft++;
                    continue;
                }
                if (binary) {
                    if (r[or].equals("NA")) r[beta]="NA";
                    else {
                        double odds=number(r[or],"OR for "+id);
                        if (odds<=0) throw new IOException("Require a positive OR for "+id);
                        r[beta]=Double.toString(Math.log(odds));
                    }
                }
                boolean match=true;
                for (int i=0;i<keys.size();i++) {
                    String name=keys.get(i), x=r[li[i]], y=q[ri[i]];
                    if (x.equals(y) || (NUMERIC.contains(name) && compare(name,x,y)==0)) continue;
                    mismatches.merge(name,1,Integer::sum);
                    match=false;
                }
                if (!match) {
                    conflicts++;
                    continue;
                }
                String[] row=new String[fields.size()];
                row[0]=q[right.snp];
                double chrom=parse(r[chr]);
                row[1]=chrom>=0 && chrom==(int)chrom?Integer.toString((int)chrom):r[chr];
                row[2]=r[bp];
                row[3]=q[ref].equals("0")?"NA":q[ref];
                row[4]=q[alt].equals("0")?"NA":q[alt];
                row[5]=r[beta];
                row[6]=q[maf];
                row[7]=r[se];
                row[8]=r[p];
                for (int i=0;i<prefix;i++) if (sort[i]>=PLINK.size()) row[sort[i]]=r[li[i]];
                rows.add(row);
            }
            assoc.check();
            freq.check();
            int onlyRight=nFreq-rows.size()-conflicts;
            manifest.put("assoc_rows",rows.size()+onlyLeft+conflicts);
            manifest.put("freq_rows",nFreq);
            manifest.put("assoc_only",onlyLeft);
            manifest.put("freq_only",onlyRight);
            manifest.put("shared_field_conflicts",conflicts);
            manifest.put("conflicts_by_column",mismatches);
            manifest.put("merged_rows",rows.size());
            if (onlyLeft+onlyRight+conflicts>0)
                warnings.add("PLINK inner join omitted "+onlyLeft+" association-only SNPs, "+onlyRight
                        +" frequency-only SNPs and "+conflicts+" SNPs with conflicting fields "+mismatches
                        +". Check the shared columns "+keys+", genome build and allele coding. No allele flips were applied.");
            if (rows.isEmpty()) throw new IOException("No variants match on "+keys+". Check --assoc and --freq");
            if (!keys.contains("A1"))
                warnings.add("The association file has no A1 key. Verify that each effect is for A1 in --freq before scoring.");
            rows.sort((x,y)->{
                for (int j=0;j<sort.length;j++) {
                    int i=sort[j];
                    int c=compare(keys.get(j),x[i],y[i]);
                    if (c!=0) return c;
                }
                return 0;
            });
            if (fields.size()>PLINK.size()) rows.replaceAll(r->Arrays.copyOf(r,PLINK.size()));
            return new Data(binary,OUTPUT,rows);
        }
    }

    private static String allele(String s) {
        return switch (s) {
            case "A" -> "A";
            case "C" -> "C";
            case "G" -> "G";
            case "T" -> "T";
            default -> s;
        };
    }

    private static int compare(String key,String a,String b) {
        if (a.equals(b)) return 0;
        if (a.equals("NA")) return 1;
        if (b.equals("NA")) return -1;
        if (!NUMERIC.contains(key)) return a.compareTo(b);
        if (key.equals("CHR") && a.length()<9 && b.length()<9 && digits(a) && digits(b))
            return Integer.compare(Integer.parseInt(a),Integer.parseInt(b));
        double x=parse(a), y=parse(b);
        if (Double.isNaN(x)) return Double.isNaN(y)?a.compareTo(b):1;
        if (Double.isNaN(y)) return -1;
        return x==y ? 0 : Double.compare(x,y);
    }

    private static boolean digits(String s) {
        for (int i=0;i<s.length();i++) if (s.charAt(i)<'0'||s.charAt(i)>'9') return false;
        return true;
    }

    private static double parse(String x) {
        try { return Double.parseDouble(x); }
        catch (NumberFormatException e) { return Double.NaN; }
    }

    private static final class Table {
        private final BufferedReader reader;
        private final String source;
        private final List<String> names;
        private final int width,snp;
        private long line;

        Table(BufferedReader reader,String source,List<String> required) throws IOException {
            this.reader=reader;
            this.source=source;
            StringTokenizer tokens=tokens();
            if (tokens==null) throw new IOException("Missing PLINK header in "+source);
            names=new ArrayList<>();
            while (tokens.hasMoreTokens()) names.add(tokens.nextToken());
            width=names.size();
            if (new HashSet<>(names).size()!=width || !names.containsAll(required))
                throw new IOException("Require unique PLINK columns including "+required+" in "+source);
            snp=names.indexOf("SNP");
        }

        private StringTokenizer tokens() throws IOException {
            for (String text;(text=reader.readLine())!=null;) {
                line++;
                if (!text.isBlank()) return new StringTokenizer(text);
            }
            return null;
        }

        String[] next() throws IOException {
            StringTokenizer tokens=tokens();
            if (tokens==null) return null;
            if (tokens.countTokens()!=width) throw new IOException("Unexpected field count in "+source+" at line "+line);
            String[] row=new String[names.size()];
            for (int j=0;j<width;j++) row[j]=tokens.nextToken();
            if (row[snp].equals("NA") || row[snp].equals("."))
                throw new IOException("Missing SNP identifier in "+source+" at line "+line);
            return row;
        }

        IOException duplicate(String id) {
            return new IOException("Duplicate SNP "+id+" in "+source+" at line "+line
                    +". Resolve duplicates before merging and scoring.");
        }
    }
}
