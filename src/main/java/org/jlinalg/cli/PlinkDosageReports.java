/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.DataInputStream;
import java.io.BufferedInputStream;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.textReader;

final class PlinkDosageReports {
    private PlinkDosageReports() {}

    record Marker(String chromosome, String position, String ref, String alt) {
        boolean has(String allele) { return ref.equals(allele) || alt.equals(allele); }
    }

    private static int index(String[] names,String key) throws IOException {
        int i = Arrays.asList(names).indexOf(key);
        if (i < 0) throw new IOException("Missing column " + key);
        return i;
    }

    private static String[] header(String line,String separator) throws IOException {
        if (line == null) throw new IOException("Empty table");
        String[] h = line.split(separator,-1);
        if (new HashSet<>(List.of(h)).size() != h.length) throw new IOException("Duplicate column in header");
        return h;
    }

    private static String[] row(String line,String[] h,String separator) throws IOException {
        if (line == null) throw new IOException("Unexpected end of table");
        String[] fields = line.split(separator,-1);
        if (fields.length != h.length) throw new IOException("Expected "+h.length+" columns, found "+fields.length);
        return fields;
    }

    // Require the selected VCF dosage field. PLINK otherwise permits an unintended GT-only import.
    static void checkVcf(Path path,String field,Map<String,Object> manifest,List<String> warnings) throws IOException {
        long missing = 0, present = 0;
        try (var in = textReader(path)) {
            String line = in.readLine();
            boolean declared = false;
            while (line != null && line.startsWith("##")) {
                if (line.startsWith("##FORMAT=<ID="+field+",")) declared = true;
                line = in.readLine();
            }
            if (!declared) throw new IOException("VCF must declare FORMAT/"+field);
            String[] h = header(line,"\t");
            if (h.length < 11 || !h[0].equals("#CHROM") || !h[8].equals("FORMAT"))
                throw new IOException("Expected VCF with at least two sample columns");
            while ((line = in.readLine()) != null) {
                String[] f = row(line,h,"\t");
                if (!f[0].matches("(?:chr)?(?:[1-9]|1[0-9]|2[0-2])")) continue;
                int pos = index(f[8].split(":",-1),field);
                for (int i=9; i<f.length; i++) {
                    String[] values = f[i].split(":",-1);
                    if (pos >= values.length || values[pos].equals(".") || values[pos].equals(".,.,.")) missing++;
                    else {
                        if (values[pos].isEmpty()) throw new IOException("Empty "+field+" token at "+f[2]);
                        present++;
                    }
                }
            }
        }
        if (present == 0) throw new IOException("No autosomal FORMAT/"+field+" values found");
        manifest.put("vcf_dosage_present",present);
        manifest.put("vcf_dosage_missing",missing);
        if (missing > 0) warnings.add("WARNING. "+missing+" VCF "+field+
                " values missing. PLINK may use available GT calls. Check the import and dosage missingness.");
    }

    static Map<String,Marker> markers(Path pvar,boolean needR2) throws IOException {
        Map<String,Marker> markers = new LinkedHashMap<>();
        try (var in = textReader(pvar)) {
            String line = in.readLine();
            while (line != null && line.startsWith("##")) line = in.readLine();
            String[] h = header(line,"[ \t]+");
            int chr = index(h,"#CHROM"), pos = index(h,"POS"), id = index(h,"ID");
            int ref = index(h,"REF"), alt = index(h,"ALT"), info = needR2 ? index(h,"INFO") : -1;
            while ((line = in.readLine()) != null) {
                String[] f = row(line,h,"[ \t]+");
                if (!f[chr].matches("[1-9]|1[0-9]|2[0-2]")) continue;
                Marker m = new Marker(f[chr],f[pos],f[ref],f[alt]);
                if (f[id].equals(".") || f[id].isBlank() || f[alt].contains(",") || f[ref].equals(f[alt])
                        || f[alt].equals(".") || f[ref].equals(".") || markers.putIfAbsent(f[id],m) != null)
                    throw new IOException("Require unique, named biallelic markers with both alleles. Check "+f[id]);
                if (needR2) {
                    String quality = null;
                    for (String token : f[info].split(";")) if (token.startsWith("R2=")) {
                        if (quality != null) throw new IOException("Repeated R2 at "+f[id]);
                        quality = token.substring(3);
                    }
                    if (quality == null) throw new IOException("P107 requires a numeric INFO/R2 at "+f[id]+". Verify the imputation field");
                    probability(quality,"R2");
                }
            }
        }
        if (markers.isEmpty()) throw new IOException("No supported autosomal variants");
        return markers;
    }

    private static BigDecimal probability(String token, String field) throws IOException {
        try {
            var value = new BigDecimal(token);
            if (value.signum() >= 0 && value.compareTo(BigDecimal.ONE) <= 0) return value;
        } catch (NumberFormatException ignored) {
            // Report the field and the required domain below.
        }
        throw new IOException("Expected "+field+" between zero and one");
    }

    private static void verifySampleIds(Path keep, Path used,int expected) throws IOException {
        try (var a = textReader(keep); var b = textReader(used)) {
            a.readLine();
            String[] h = header(b.readLine(),"[ \t]+");
            h[0] = h[0].replaceFirst("^#","");
            int iid = index(h,"IID");
            int fid = Arrays.asList(h).indexOf("FID");
            for (int i=0; i<expected; i++) {
                String[] selected = a.readLine().split("\t",-1);
                String[] fields = row(b.readLine(),h,"[ \t]+");
                if (!selected[0].equals(fid < 0 ? "0" : fields[fid]) || !selected[1].equals(fields[iid]))
                    throw new IOException("PLINK used a different sample or order. Check sample-ledger.tsv");
            }
            if (a.readLine()!=null || b.readLine()!=null) throw new IOException("PLINK sample membership changed");
        }
    }

    static void glm(Path dir,String model,PlinkDosageCohort.Info info,Map<String,Marker> markers,
                    Map<String,Object> manifest,List<String> warnings,boolean p107) throws IOException {
        boolean binary = !model.equals("linear");
        String suffix = model.equals("firth-fallback") ? "logistic.hybrid" : model;
        Path raw = dir.resolve("result.TRAIT.glm."+suffix);
        if (!Files.isRegularFile(raw)) throw new IOException("Expected "+suffix+" results. Check PLINK trait type and binary coding");
        verifySampleIds(dir.resolve("keep.tsv"),Path.of(raw+".id"),info.used());
        var seen = new HashSet<String>();
        int failed = 0, firth = 0;
        try (var in = textReader(raw); var out = Files.newBufferedWriter(dir.resolve("results.tsv"))) {
            String[] h = header(in.readLine(),"\t");
            int chr = index(h,"#CHROM"), pos = index(h,"POS"), id = index(h,"ID"), test = index(h,"TEST");
            int ref = index(h,"REF"), alt = index(h,"ALT"), a1 = index(h,"A1"), freq = index(h,"A1_FREQ");
            int n = index(h,"OBS_CT"), beta = index(h,binary ? "OR" : "BETA"), se = index(h,binary ? "LOG(OR)_SE" : "SE");
            int p = index(h,"P"), err = index(h,"ERRCODE");
            int method = model.equals("firth-fallback") ? index(h,"FIRTH?") : -1;
            if (p107) for (String key : List.of("A1_CT","ALLELE_CT","A1_CASE_CT","A1_CTRL_CT",
                    "CASE_ALLELE_CT","CTRL_ALLELE_CT","A1_CASE_FREQ","A1_CTRL_FREQ")) index(h,key);
            out.write("ID\tREF\tALT\tA1\tA1_FREQ\tOBS_CT\tBETA\tSE\tP\tFIRTH\tSTATUS\n");
            for (String line; (line = in.readLine()) != null;) {
                String[] f = row(line,h,"\t");
                Marker m = markers.get(f[id]);
                if (m == null || !seen.add(f[id]) || !f[test].equals("ADD") || !m.has(f[a1])
                        || !m.equals(new Marker(f[chr],f[pos],f[ref],f[alt])))
                    throw new IOException("Unexpected GLM marker, allele or test at "+f[id]);
                String fit = method >= 0 ? f[method] : model.equals("firth") ? "Y" : "N";
                String effect = "NA", std = "NA", value = "NA", status = f[err];
                if (status.equals(".")) {
                    int observed = Integer.parseInt(f[n]);
                    if (observed < 1 || observed > info.used() || !Set.of("Y","N").contains(fit))
                        throw new IOException("Unexpected GLM count or method at "+f[id]);
                    probability(f[freq],"A1_FREQ");
                    probability(f[p],"P");
                    double b = Double.parseDouble(f[beta]), s = Double.parseDouble(f[se]);
                    if (binary) b = Math.log(b);
                    if (Double.isFinite(b) && Double.isFinite(s) && s > 0) {
                        effect = binary ? Double.toString(b) : f[beta];
                        std = f[se];
                        value = f[p];
                        status = "PASS";
                        if (fit.equals("Y")) firth++;
                    } else status = "UNREPORTABLE_ESTIMATE";
                }
                if (!status.equals("PASS")) failed++;
                out.write(String.join("\t",f[id],f[ref],f[alt],f[a1],f[freq],f[n],effect,std,value,fit,status)+"\n");
            }
        }
        if (seen.isEmpty() || !p107 && seen.size()!=markers.size())
            throw new IOException("GLM returned an incomplete marker set");
        manifest.put("reported",seen.size());
        manifest.put("removed_before_fit",markers.size()-seen.size());
        manifest.put("firth_successes",firth);
        manifest.put("failed_estimates",failed);
        if (p107 && markers.size() != seen.size())
            warnings.add("WARNING. PLINK filtered "+(markers.size()-seen.size())+" markers before regression. Inspect result.log for R2 and MAC exclusions.");
        if (failed > 0) warnings.add("WARNING. "+failed+" unavailable estimates. Exclude non-PASS rows. Review the original ERRCODE column.");
    }

    static Path matrixPath(Path dir, boolean squared, boolean haplotype) {
        return dir.resolve("panel." + (haplotype ? "phased" : "unphased") + ".vcor" + (squared ? "2" : "1") + ".bin");
    }

    static void matrix(Path dir,String stat,String order,Map<String,Marker> markers,
                       Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path file = matrixPath(dir, stat.equals("r2"), "haplotype".equals(manifest.get("ld_mode")));
        long cells = (long)markers.size()*markers.size();
        if (Files.size(file)!=8*cells) throw new IOException("Unexpected square LD matrix length");
        try (var ids = textReader(Path.of(file+".vars")); var out = Files.newBufferedWriter(dir.resolve("markers.tsv"))) {
            out.write("ID\tCHROM\tPOS\tREF\tALT\n");
            for (var entry : markers.entrySet()) {
                if (!entry.getKey().equals(ids.readLine())) throw new IOException("LD matrix order differs from PVAR");
                Marker m = entry.getValue();
                out.write(String.join("\t",entry.getKey(),m.chromosome,m.position,m.ref,m.alt)+"\n");
            }
            if (ids.readLine()!=null) throw new IOException("Extra LD marker");
        }
        long missing = 0;
        try (var in = new DataInputStream(new BufferedInputStream(Files.newInputStream(file)))) {
            for (long i=0; i<cells; i++) {
                double x = Double.longBitsToDouble(Long.reverseBytes(in.readLong()));
                if (Double.isNaN(x)) missing++;
                else if (!Double.isFinite(x) || x > 1+1e-12 || x < (stat.equals("r") ? -1-1e-12 : -1e-12))
                    throw new IOException("Invalid LD value at zero-based cell "+i);
            }
        }
        manifest.put("ld_cells",cells);
        manifest.put("undefined",missing);
        manifest.put("orientation",order);
        if (missing > 0) warnings.add("WARNING. "+missing+" undefined LD cells remain NaN. Inspect panel.vmiss and panel.acount.");
        if (order.equals("major")) warnings.add("WARNING. Signs use the panel major allele. Check panel.acount, or use --allele-order ref before harmonization.");
    }

    static int candidates(Path input,Path dir,Map<String,Marker> markers,boolean p107,
                          Map<String,Object> manifest) throws IOException {
        var seen = new HashSet<String>();
        int passed = 0;
        try (var in = textReader(input);
             var out = Files.newBufferedWriter(dir.resolve("candidates.tsv"));
             var audit = Files.newBufferedWriter(dir.resolve("candidate-audit.tsv"))) {
            var h = header(in.readLine(),"\t");
            int id = index(h,"ID"), effect = index(h,"A1"), p = index(h,"P"), info = p107 ? index(h,"INFO") : -1;
            out.write("ID\tA1\tP\n");
            audit.write("ID\tSTATUS\n");
            for (String line; (line = in.readLine()) != null;) {
                var f = row(line,h,"\t");
                Marker m = markers.get(f[id]);
                if (m == null || !m.has(f[effect]) || !seen.add(f[id]))
                    throw new IOException("Unknown or duplicate marker, or allele mismatch at "+f[id]);
                BigDecimal value = probability(f[p],"P");
                String status = "PASS";
                if (p107) {
                    BigDecimal quality = probability(f[info],"INFO");
                    if (value.compareTo(new BigDecimal("2.5e-8")) >= 0) status = "P_NOT_SIGNIFICANT";
                    else if (quality.compareTo(new BigDecimal("0.8")) <= 0) status = "LD_INFO_NOT_ABOVE_0.8";
                }
                audit.write(f[id]+"\t"+status+"\n");
                if (status.equals("PASS")) {
                    out.write(f[id]+"\t"+f[effect]+"\t"+f[p]+"\n");
                    passed++;
                }
            }
        }
        if (seen.isEmpty()) throw new IOException("Empty association file");
        manifest.put("association_rows",seen.size());
        manifest.put("submitted",passed);
        return passed;
    }

    static void clumps(Path dir,Map<String,Marker> markers,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        Path result = dir.resolve("result.clumps");
        var indices = new HashSet<String>();
        var accepted = new HashSet<String>();
        try (var rows = textReader(dir.resolve("candidates.tsv"))) {
            rows.readLine();
            for (String s; (s=rows.readLine()) != null;) accepted.add(s.substring(0,s.indexOf('\t')));
        }
        if (Files.isRegularFile(result)) {
            try (var in = textReader(result)) {
                var h = header(in.readLine(),"\t");
                int id = index(h,"ID"), p = index(h,"P"), total = index(h,"TOTAL");
                for (String line; (line = in.readLine()) != null;) {
                    var f = row(line,h,"\t");
                    if (!markers.containsKey(f[id]) || !accepted.contains(f[id]) || !indices.add(f[id]) || Integer.parseInt(f[total])<0)
                        throw new IOException("Invalid clump at "+f[id]);
                    probability(f[p],"P");
                }
            }
        }
        else if (!Files.readString(dir.resolve("result.log")).contains("No significant --clump results"))
            throw new IOException("Missing clump output without an upstream empty-result notice");
        manifest.put("index_count",indices.size());
        if (indices.isEmpty()) warnings.add("WARNING. No index variants reported. Check the p-value and panel filters.");
    }
}
