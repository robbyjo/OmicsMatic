/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import java.util.zip.ZipFile;

/** P201 File S1. R write.table has a quoted gene row name but no row-name header. */
final class ColocIntervalInput {
    private ColocIntervalInput() {}

    record Entry(String trait,String gene,ColocPriorInput.Row row,String reported,Double lower,Double upper) {}

    private static final String RELEASE="177d3af8132a7b7d1a59d8011ab6d3053e6c48569cc62ed2c35936a934141e9f";
    private static final String PREFIX="SupplementaryFile1_COLOC/";
    private static final String SUFFIX="_coloc_res_sensitivity.tsv";
    private static final String HEADER="\"PP0\"\t\"PP1\"\t\"PP2\"\t\"PP3\"\t\"PP4\"\t\"NsnpsColoc\""
            +"\t\"sensitivityRule\"\t\"sensitivityp12lower\"\t\"sensitivityp12upper\"\t\"note\""
            +"\t\"sensitivityPassrule\"\t\"PP4_PP3\"";
    private static final Pattern GENE=Pattern.compile("\"(ENSG[0-9]{11})\"");
    private static final Pattern RULE=Pattern.compile("\" *H4 *> *0\\.8 *& *H4 */ *H3 *> *5 *\"");
    private static final int MAX_BYTES=32*1024*1024;

    static List<Entry> read(Path file) throws IOException {
        var entries=new ArrayList<Entry>();
        String name=file.getFileName().toString();
        if (name.endsWith(".zip")) {
            if (Files.size(file)!=1631944 || !RELEASE.equals(FollowupSupport.hash(file)))
                throw new IOException("Restore the original FileS1_COLOC.zip from P201. Do not repackage it");
            try (var zip=new ZipFile(file.toFile())) {
                var members=zip.stream().filter(e->e.getName().startsWith(PREFIX) && e.getName().endsWith(SUFFIX))
                        .sorted(Comparator.comparing(java.util.zip.ZipEntry::getName)).toList();
                if (members.size()!=13) throw new IOException("Expected 13 P201 trait tables");
                var traits=new HashSet<String>();
                for (var member:members) {
                    String trait=trait(member.getName().substring(PREFIX.length()));
                    if (!traits.add(trait)) throw new IOException("Duplicate P201 trait "+trait);
                    int before=entries.size();
                    try (var stream=zip.getInputStream(member)) {
                        table(stream,trait,entries);
                    }
                    if (entries.size()-before!=1977) throw new IOException("Expected 1977 genes in "+trait);
                }
            }
        } else {
            boolean gzip=name.endsWith(".gz");
            String trait=trait(gzip ? name.substring(0,name.length()-3) : name);
            if (Files.size(file)>MAX_BYTES) throw new IOException("Split P201 tables larger than 32 MiB");
            try (var raw=Files.newInputStream(file); var stream=gzip ? new GZIPInputStream(raw) : raw) {
                table(stream,trait,entries);
            }
        }
        return List.copyOf(entries);
    }

    private static String trait(String name) throws IOException {
        if (!name.endsWith(".tsv")) throw new IOException("Use a P201 .tsv, .tsv.gz or the original FileS1_COLOC.zip");
        String id=name.substring(0,name.length()-(name.endsWith(SUFFIX) ? SUFFIX.length() : 4));
        if (id.isBlank() || id.length()>256 || !id.equals(id.strip()) || id.contains("|") || id.contains("/")
                || id.contains("\\") || id.indexOf('\ufffd')>=0 || id.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Choose a valid P201 trait filename without the reserved | delimiter");
        return id;
    }

    private static void table(InputStream stream,String trait,List<Entry> entries) throws IOException {
        byte[] bytes=stream.readNBytes(MAX_BYTES+1);
        if (bytes.length>MAX_BYTES) throw new IOException("Split P201 tables larger than 32 MiB uncompressed");
        try (var in=new BufferedReader(new InputStreamReader(new ByteArrayInputStream(bytes),StandardCharsets.UTF_8.newDecoder()))) {
            if (!HEADER.equals(in.readLine()))
                throw new IOException("Restore the original 12 quoted P201 headers without a gene header in "+trait);
            var genes=new HashSet<String>();
            int line=1;
            for (String s;(s=in.readLine())!=null;) {
                line++;
                try {
                    if (entries.size()>=100000) throw new IllegalArgumentException("Split into at most 100000 rows");
                    if (s.length()>4096) throw new IllegalArgumentException("Overlong P201 record");
                    Entry entry=parse(trait,s.split("\t",-1));
                    if (!genes.add(entry.gene())) throw new IllegalArgumentException("Duplicate gene "+entry.gene());
                    entries.add(entry);
                } catch (IllegalArgumentException e) {
                    throw new IOException("P201 "+trait+" line "+line+". "+e.getMessage(),e);
                }
            }
            if (genes.isEmpty()) throw new IOException("No P201 rows for "+trait);
        } catch (java.nio.charset.CharacterCodingException e) {
            throw new IOException("Restore UTF-8 input for "+trait,e);
        }
    }

    private static Entry parse(String trait,String[] v) {
        if (v.length!=13) throw new IllegalArgumentException("Expected a gene row name and 12 fields");
        var id=GENE.matcher(v[0]);
        if (!id.matches()) throw new IllegalArgumentException("Expected a quoted ENSG identifier with 11 digits");
        String gene=id.group(1);
        if (v[10].equals("\"No shared variants\"")) {
            for (int i=1;i<v.length;i++) if (i!=10 && !v[i].equals("NA"))
                throw new IllegalArgumentException("No shared variants requires NA in every result field");
            return new Entry(trait,gene,null,"NA",null,null);
        }
        if (!v[10].equals("\"ok\"") || !RULE.matcher(v[7]).matches())
            throw new IllegalArgumentException("Check the P201 note and quoted H4 > 0.8 & H4/H3 > 5 rule");
        String reported=switch (v[11]) {
            case "\"PASS\"" -> "PASS";
            case "\"FAIL\"" -> "FAIL";
            default -> throw new IllegalArgumentException("Expected quoted PASS or FAIL");
        };
        Double lower=bound(v[8]), upper=bound(v[9]);
        if ((lower==null)!=(upper==null) || lower!=null && lower>upper)
            throw new IllegalArgumentException("Supply ordered bounds or NA for both");
        if (!v[6].matches("[1-9][0-9]*")) throw new IllegalArgumentException("Expected a positive NsnpsColoc");
        int n=Integer.parseInt(v[6]);
        double[] pp=new double[5];
        double sum=0;
        for (int i=0;i<5;i++) {
            pp[i]=ColocPriorInput.number(v[i+1]);
            if (pp[i]<0 || pp[i]>1) throw new IllegalArgumentException("Posterior outside [0,1]");
            sum+=pp[i];
        }
        if (Math.abs(sum-1)>1e-8) throw new IllegalArgumentException("PP0 through PP4 must sum to one");
        if (n==1 && pp[3]!=0) throw new IllegalArgumentException("A single shared variant requires PP3 = 0");
        // The ratio is printed independently of the two rounded posterior columns.
        double ratio=pp[4]/pp[3];
        if (ratio==Double.POSITIVE_INFINITY ? !v[12].equals("Inf") :
                !Double.isFinite(ratio) || Math.abs(ColocPriorInput.number(v[12])-ratio)>1e-12*ratio)
            throw new IllegalArgumentException("Check PP4_PP3 against PP4 divided by PP3");
        // P201 intersects both datasets before calling coloc.abf, so both sizes equal NsnpsColoc.
        double marginal=adjust(1e-4,n);
        var priors=new ColocPriorMath.Priors(marginal,marginal,adjust(1e-5,n));
        var row=new ColocPriorInput.Row(trait+"|"+gene,n,pp,priors,null);
        return new Entry(trait,gene,row,reported,lower,upper);
    }

    private static double adjust(double p,int n) {
        return n*p>=1 ? 1/(n+1.0) : p;
    }

    private static Double bound(String value) {
        if (value.equals("NA")) return null;
        if (value.length()<3 || !value.startsWith("\"") || !value.endsWith("\""))
            throw new IllegalArgumentException("Expected a quoted p12 or NA");
        double x=ColocPriorInput.number(value.substring(1,value.length()-1));
        if (!(x>0 && x<1)) throw new IllegalArgumentException("Require a p12 bound strictly between zero and one");
        return x;
    }
}
