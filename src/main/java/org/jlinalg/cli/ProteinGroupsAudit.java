/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Extract original protein-group measurements without filtering or inferring missing values. */
final class ProteinGroupsAudit {
    private ProteinGroupsAudit() {}
    private static final String P014 = "7cf929b216a3f8bcaef9639978e8dadd3db30100f150633d92d3586736d34603";
    private static final String PEPTIDES = "Peptides ", COVERAGE = "Sequence coverage ", INTENSITY = "Intensity ";
    private static final String[] FLAGS = {"Reverse","Potential contaminant","Only identified by site"};
    private static final Pattern DECIMAL = Pattern.compile("[+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");
    private static final Pattern COUNT = Pattern.compile("[0-9]+");

    static void run(AnalysisFileSupport.Pin pin, Path dir, Map<String,String> options,
                    Map<String,Object> manifest, List<String> warnings) throws IOException {
        String format = FollowupSupport.required(options,"format");
        manifest.put("format",format);
        manifest.put("input_sha256",pin.sha256());
        manifest.put("vendor_search","SKIPPED");
        if (!format.equals("p014") && !format.equals("tsv"))
            throw new IOException("Choose --format tsv or --format p014");
        if (format.equals("p014") && !pin.sha256().equals(P014))
            throw new IOException("Restore the original P014 Supplementary Table 15 workbook. "
                    +"For an independent proteinGroups.txt export use --format tsv");
        try (var groups = Files.newBufferedWriter(dir.resolve("groups.tsv"));
             var measurements = Files.newBufferedWriter(dir.resolve("measurements.tsv"));
             var peptides = Files.newBufferedWriter(dir.resolve("peptides.tsv"));
             var coverage = Files.newBufferedWriter(dir.resolve("coverage.tsv"));
             var intensity = Files.newBufferedWriter(dir.resolve("intensity.tsv"));
             var samples = Files.newBufferedWriter(dir.resolve("samples.tsv"))) {
            var audit = new Audit(groups,measurements,peptides,coverage,intensity);
            if (format.equals("p014")) {
                manifest.put("worksheet","proteinGroups");
                try (var book = new DeepRipeWorkbook(pin.path())) {
                    book.rows("proteinGroups",(row,fields) -> {
                        if (row==2) audit.header(fields);
                        else if (row>=3 && row<=35) audit.accept(row,fields);
                    });
                }
                if (audit.n!=33) throw new IOException("Expected 33 protein groups on rows 3 through 35");
                warnings.add("P014. Table 15 does not identify the acquisition mode. Keep DDA and DIA attribution open.");
            } else {
                try (var table = new MaxQuantTable(pin.path())) {
                    audit.header(table.header());
                    while (table.next()) audit.accept(audit.n+2,table.row());
                }
            }
            pin.check();
            audit.finish(samples,manifest,warnings);
        }
    }

    private static void check(boolean ok,String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    private static String label(String value,long line) throws IOException {
        check(!value.contains("\uFFFD") && value.codePoints().noneMatch(Character::isISOControl),
                "Invalid UTF-8 or control character on row "+line);
        return value;
    }

    private static BigDecimal number(String token,String column,long row,boolean count) throws IOException {
        if (token.isEmpty() || token.equals("NA")) return null;
        if (token.length()<=128 && (count ? COUNT : DECIMAL).matcher(token).matches()) {
            try {
                BigDecimal x = new BigDecimal(token);
                if (x.scale()>=-1024 && x.scale()<=1024) return x;
            } catch (NumberFormatException ignored) {
                // Report the original field below.
            }
        }
        throw new IOException("Expected a nonnegative "+(count ? "integer" : "decimal")+" in "+column+" on row "+row);
    }

    private static String display(BigDecimal value) {
        return value==null ? "NA" : value.stripTrailingZeros().toPlainString();
    }
    private static String positive(BigDecimal value) {
        return value==null ? "NA" : value.signum()==0 ? "0" : "1";
    }

    private static final class Sample {
        final String name;
        final int p,c,i;
        long pp,cp,ip,zeroIntensity,zeroPeptides,disagree,mp,mc,mi;
        BigDecimal sum=BigDecimal.ZERO;

        Sample(String name, Map<String,Integer> columns) {
            this.name=name;
            p=columns.get(PEPTIDES+name);
            c=columns.get(COVERAGE+name+" [%]");
            i=columns.get(INTENSITY+name);
        }
        void accumulate(BigDecimal peptides, BigDecimal coverage, BigDecimal intensity) {
            if (peptides==null) mp++;
            else if (peptides.signum()>0) pp++;
            if (coverage==null) mc++;
            else if (coverage.signum()>0) cp++;
            if (intensity==null) mi++;
            else {
                sum=sum.add(intensity);
                if (intensity.signum()>0) ip++;
            }
            if (peptides!=null && intensity!=null) {
                if (peptides.signum()>0 && intensity.signum()==0) zeroIntensity++;
                if (peptides.signum()==0 && intensity.signum()>0) zeroPeptides++;
            }
            if (peptides!=null && coverage!=null && peptides.signum()!=coverage.signum()) disagree++;
        }
    }

    private static final class Audit {
        final Writer groups, measurements, peptideMatrix, coverageMatrix, intensityMatrix;
        final List<Sample> samples = new ArrayList<>();
        final Map<String,Integer> columns = new HashMap<>();
        long n, different, incomplete, missingMsms, marked, prefixed;
        Audit(Writer g,Writer m,Writer p,Writer c,Writer i) {
            groups=g;
            measurements=m;
            peptideMatrix=p;
            coverageMatrix=c;
            intensityMatrix=i;
        }

        void header(List<String> fields) throws IOException {
            var pep=new LinkedHashSet<String>();
            var cover=new LinkedHashSet<String>();
            var inten=new LinkedHashSet<String>();
            for (int k=0;k<fields.size();k++) {
                String key=label(fields.get(k),1);
                check(!key.isBlank() && key.equals(key.strip()) && columns.put(key,k)==null,
                        "Check blank, padded or repeated header "+key);
                if (key.startsWith(PEPTIDES)) pep.add(key.substring(PEPTIDES.length()));
                if (key.startsWith(INTENSITY)) inten.add(key.substring(INTENSITY.length()));
                if (key.startsWith(COVERAGE) && !key.equals("Sequence coverage [%]")) {
                    check(key.endsWith(" [%]"),"Expected Sequence coverage SAMPLE [%] at "+key);
                    cover.add(key.substring(COVERAGE.length(),key.length()-4));
                }
            }
            for (String key : List.of("Protein IDs","Intensity","MS/MS count"))
                check(columns.containsKey(key),"Missing column "+key);
            check(!pep.isEmpty(),"No Peptides SAMPLE columns. Use an export with measurements by sample");
            var union=new LinkedHashSet<>(pep);
            union.addAll(cover);
            union.addAll(inten);
            for (String key : union) {
                check(!key.isBlank() && key.equals(key.strip()) && !key.equals("ROW") && !key.equals("PROTEIN_IDS"),
                        "Blank, padded or reserved sample name "+key);
                check(pep.contains(key) && cover.contains(key) && inten.contains(key),
                        "Supply Peptides, Sequence coverage [%] and Intensity for the same sample "+key);
                samples.add(new Sample(key,columns));
            }
            for (var w : List.of(peptideMatrix,coverageMatrix,intensityMatrix))
                w.write("ROW\tPROTEIN_IDS\t"+String.join("\t",pep)+"\n");
            groups.write("ROW\tPROTEIN_IDS\tGENE_NAMES\tPROTEIN_NAMES\tMEMBERS\tCON_IDS\tREV_IDS\tREVERSE\tCONTAMINANT\tSITE_ONLY\tMSMS\tREPORTED\tSUM\tDELTA\tSTATUS\n");
            measurements.write("ROW\tSAMPLE\tPEPTIDES\tCOVERAGE_PCT\tINTENSITY\tPEPTIDE_POSITIVE\tCOVERAGE_POSITIVE\tINTENSITY_POSITIVE\n");
        }

        private String optional(List<String> row,String key,long line) throws IOException {
            Integer index=columns.get(key);
            return index==null ? "NA" : label(row.get(index),line);
        }

        void accept(long line,List<String> row) throws IOException {
            // The pinned workbook can omit trailing metadata after the measurements.
            check(!samples.isEmpty() && row.size()>columns.get("MS/MS count") &&
                    row.size()>columns.get("Intensity") && row.size()>columns.get("Protein IDs"),
                    "Missing group fields on row "+line);
            String ids=label(row.get(columns.get("Protein IDs")),line);
            String[] members=ids.split(";",-1);
            int contaminants=0,reverse=0;
            for (String member:members) {
                check(!member.isBlank() && member.equals(member.strip()) && !member.equals("NA"),
                        "Check protein IDs on row "+line);
                if (member.startsWith("CON__")) contaminants++;
                if (member.startsWith("REV__")) reverse++;
            }
            if (contaminants+reverse>0) prefixed++;
            String[] flags=new String[FLAGS.length];
            boolean any=false;
            for (int j=0;j<FLAGS.length;j++) {
                String token=optional(row,FLAGS[j],line);
                check(!columns.containsKey(FLAGS[j]) || token.isEmpty() || token.equals("+"),
                        "Expected blank or + in "+FLAGS[j]+" on row "+line);
                flags[j]=token;
                any|=token.equals("+");
            }
            if (any) marked++;
            String msms=row.get(columns.get("MS/MS count"));
            if (number(msms,"MS/MS count",line,true)==null) missingMsms++;
            String total=row.get(columns.get("Intensity"));
            BigDecimal reported=number(total,"Intensity",line,false);
            BigDecimal sum=BigDecimal.ZERO;
            String prefix=line+"\t"+ids;
            peptideMatrix.write(prefix);
            coverageMatrix.write(prefix);
            intensityMatrix.write(prefix);
            for (var s:samples) {
                String p=row.get(s.p), c=row.get(s.c), i=row.get(s.i);
                BigDecimal peptides=number(p,PEPTIDES+s.name,line,true);
                BigDecimal coverage=number(c,COVERAGE+s.name+" [%]",line,false);
                BigDecimal intensity=number(i,INTENSITY+s.name,line,false);
                check(coverage==null || coverage.compareTo(BigDecimal.valueOf(100))<=0,
                        "Coverage exceeds 100% for "+s.name+" on row "+line);
                s.accumulate(peptides,coverage,intensity);
                if (intensity==null) sum=null;
                else if (sum!=null) sum=sum.add(intensity);
                measurements.write(line+"\t"+s.name+"\t"+p+"\t"+c+"\t"+i+"\t"+positive(peptides)
                        +"\t"+positive(coverage)+"\t"+positive(intensity)+"\n");
                peptideMatrix.write("\t"+p);
                coverageMatrix.write("\t"+c);
                intensityMatrix.write("\t"+i);
            }
            peptideMatrix.write('\n');
            coverageMatrix.write('\n');
            intensityMatrix.write('\n');
            BigDecimal delta=sum==null || reported==null ? null : reported.subtract(sum);
            String status="MATCH";
            if (delta==null) { status="INCOMPLETE"; incomplete++; }
            else if (delta.signum()!=0) { status="DIFFERENT"; different++; }
            groups.write(prefix+"\t"+optional(row,"Gene names",line)+"\t"+optional(row,"Protein names",line)
                    +"\t"+members.length+"\t"+contaminants+"\t"+reverse+"\t"+String.join("\t",flags)
                    +"\t"+msms+"\t"+total+"\t"+display(sum)+"\t"+display(delta)+"\t"+status+"\n");
            n++;
        }

        void finish(Writer out, Map<String,Object> m, List<String> warnings) throws IOException {
            check(n!=0,"No protein groups. Supply the original table with its header and data rows");
            long missing=0,zeroIntensity=0,zeroPeptides=0,disagree=0;
            out.write("SAMPLE\tGROUPS\tPEPTIDE_POSITIVE\tCOVERAGE_POSITIVE\tINTENSITY_POSITIVE"
                    +"\tPEPTIDE_WITH_ZERO_INTENSITY\tINTENSITY_WITH_ZERO_PEPTIDES\tPEPTIDE_COVERAGE_MISMATCH"
                    +"\tMISSING_PEPTIDES\tMISSING_COVERAGE\tMISSING_INTENSITY\tINTENSITY_SUM\n");
            for (Sample s:samples) {
                missing+=s.mp+s.mc+s.mi;
                zeroIntensity+=s.zeroIntensity;
                zeroPeptides+=s.zeroPeptides;
                disagree+=s.disagree;
                out.write(s.name+"\t"+n+"\t"+s.pp+"\t"+s.cp+"\t"+s.ip+"\t"+s.zeroIntensity+"\t"+s.zeroPeptides
                        +"\t"+s.disagree+"\t"+s.mp+"\t"+s.mc+"\t"+s.mi+"\t"+(s.mi==n?"NA":display(s.sum))+"\n");
            }
            m.put("groups",n);
            m.put("samples",samples.size());
            m.put("measurements",n*samples.size());
            m.put("different_totals",different);
            m.put("incomplete_totals",incomplete);
            m.put("flagged_groups",marked);
            m.put("groups_with_prefixed_ids",prefixed);
            m.put("peptide_with_zero_intensity",zeroIntensity);
            m.put("intensity_with_zero_peptides",zeroPeptides);
            m.put("peptide_coverage_mismatch",disagree);
            warnings.add("WARNING. This audit reads existing measurements. Licensed MaxQuant and MaxDIA searches "
                    +"were skipped. Use a licensed installation for a new search.");
            if (different>0) warnings.add("WARNING. "+different+" reported totals differ from the specimen sums. "
                    +"Compare REPORTED, SUM and DELTA in groups.tsv. Keep the published totals until reconciled.");
            if (zeroIntensity+zeroPeptides+disagree>0)
                warnings.add("WARNING. "+zeroIntensity+" measurements have positive peptide counts with zero intensity, "
                        +zeroPeptides+" have positive intensity with zero peptides and "+disagree+" differ in peptide "
                        +"and coverage presence. Inspect measurements.tsv before selecting groups.");
            if (missing+missingMsms+incomplete>0)
                warnings.add("WARNING. "+missing+" missing specimen values, "+missingMsms+" missing MS/MS counts and "
                        +incomplete+" incomplete total comparisons. Sample sums use available intensities. "
                        +"Check missing counts in samples.tsv before comparing totals.");
            var absent=Arrays.stream(FLAGS).filter(key -> !columns.containsKey(key)).toList();
            if (!absent.isEmpty())
                warnings.add("WARNING. Missing flag columns appear as NA in groups.tsv. Check the original export for "
                        +String.join(", ",absent)+".");
            if (marked+prefixed>0)
                warnings.add("WARNING. All rows retained, including "+marked+" flagged groups and "+prefixed
                        +" groups with CON__ or REV__ members. Review flags and identifiers separately.");
        }
    }
}
