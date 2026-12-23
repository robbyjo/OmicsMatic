/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.ZipFile;
import javax.xml.stream.*;
import org.jlinalg.stats.JointLeadSelection;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R010 Supplementary Table 5 reports a second fit, after lead selection. */
final class StudyJointWorkbook {
    private StudyJointWorkbook() {}
    static final String SHA = "9d98d479da85d937465cef5018081e7e3e20fe569dd450b9eb2686f589ee50cf";
    private static final String[] HEADER = ("region R2.group chrom genpos pos.hg38 rsid pheno allele0 allele1 "
            + "a1freq beta_marginal se_marginal pval_marginal beta_joint se_joint pval_joint pip method").split(" ");
    private static final String[] OUTPUT = ("source_row region r2_group chrom genpos pos_hg38 rsid pheno allele0 "
            + "allele1 a1freq beta_marginal se_marginal marginal_log10p beta_joint se_joint joint_log10p pip "
            + "method stage marginal joint direction magnitude concordant").split(" ");

    static void run(AnalysisFileSupport.Pin pin, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        if (!SHA.equals(pin.sha256()))
            throw new IOException("Restore the original R010 Supplementary Tables workbook "
                    + "41588_2025_2355_MOESM4_ESM.xlsx. SHA-256 mismatch");
        pin.check();
        var factory = XMLInputFactory.newDefaultFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD,false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES,false);
        var susie = new Counts("SuSie","POST_REFIT");
        var wakefield = new Counts("Wakefield","WAKEFIELD_SEPARATE");
        try (var zip = new ZipFile(pin.path().toFile());
             var out = output(dir,"published.tsv",OUTPUT)) {
            var labels = sharedStrings(zip,factory);
            try (var stream = part(zip,"xl/worksheets/sheet8.xml",60_000_000)) {
                var xml = factory.createXMLStreamReader(stream);
                try {
                    read(xml,labels,out,susie,wakefield);
                } finally { xml.close(); }
            }
        } catch (XMLStreamException | IndexOutOfBoundsException | NumberFormatException ex) {
            throw new IOException("Check the original R010 workbook, ST5 layout and shared strings",ex);
        }
        pin.check();
        if (susie.rows != 42498 || wakefield.rows != 824)
            throw new IOException("Unexpected R010 ST5 method counts. Restore the original workbook");
        try (var out = output(dir,"summary.tsv","method","stage","rows","concordant","discordant",
                "joint_only","magnitude_only","joint_and_magnitude","other","marginal_inf","joint_inf")) {
            susie.write(out);
            wakefield.write(out);
        }
        manifest.put("worksheet","ST5");
        manifest.put("workbook_sha256",pin.sha256());
        manifest.put("post_refit_rows",susie.rows);
        manifest.put("wakefield_rows",wakefield.rows);
        warnings.add("ST5 contains refitted SuSie estimates. " + (susie.rows - susie.concordant)
                + " rows differ from the initial filter when it is reapplied. Obtain the original first fit "
                + "before drawing conclusions about selection. Wakefield rows are outside this comparison.");
        warnings.add("Both P columns are negative base-10 logarithms. Retained "
                + (susie.jointInf + wakefield.jointInf) + " reported joint Inf values. "
                + "Treat them as underflow and use source_row to distinguish leads within a group and phenotype.");
    }

    private static InputStream part(ZipFile zip, String name, long limit) throws IOException {
        var entry = zip.getEntry(name);
        if (entry == null || entry.getSize() < 1 || entry.getSize() > limit)
            throw new IOException("Missing or oversized R010 part " + name);
        return new BufferedInputStream(zip.getInputStream(entry));
    }

    private static List<String> sharedStrings(ZipFile zip, XMLInputFactory factory)
            throws IOException, XMLStreamException {
        var labels = new ArrayList<String>();
        try (var stream = part(zip,"xl/sharedStrings.xml",7_000_000)) {
            var xml = factory.createXMLStreamReader(stream);
            var text = new StringBuilder();
            try {
                while (xml.hasNext()) {
                    int event = xml.next();
                    if (event == XMLStreamConstants.START_ELEMENT && xml.getLocalName().equals("t"))
                        text.append(xml.getElementText());
                    if (event == XMLStreamConstants.END_ELEMENT && xml.getLocalName().equals("si")) {
                        labels.add(text.toString());
                        text.setLength(0);
                    }
                }
            } finally { xml.close(); }
        }
        return labels;
    }

    private static void read(XMLStreamReader xml, List<String> labels, VariantScoreAnalysis.TableWriter out,
                             Counts susie, Counts wakefield) throws IOException, XMLStreamException {
        int row = 0, col = -1;
        boolean string = false;
        String[] fields = new String[HEADER.length];
        while (xml.hasNext()) {
            int event = xml.next();
            if (event == XMLStreamConstants.START_ELEMENT) {
                switch (xml.getLocalName()) {
                    case "row" -> {
                        if (++row != Integer.parseInt(xml.getAttributeValue(null,"r")))
                            throw new IOException("Unexpected ST5 row order at " + row);
                        Arrays.fill(fields,"");
                    }
                    case "c" -> {
                        String address = xml.getAttributeValue(null,"r");
                        // ST5 continues through AK. Never interpret AA, AB, ... as another A.
                        col = Character.isDigit(address.charAt(1)) ? address.charAt(0) - 'A' : -1;
                        string = "s".equals(xml.getAttributeValue(null,"t"));
                    }
                    case "v" -> {
                        if (col >= 0 && col < fields.length) {
                            String raw = xml.getElementText();
                            fields[col] = string ? labels.get(Integer.parseInt(raw)) : raw;
                        }
                    }
                }
            } else if (event == XMLStreamConstants.END_ELEMENT && xml.getLocalName().equals("row")) {
                if (row == 3 && !Arrays.equals(fields,HEADER))
                    throw new IOException("Unexpected column labels in R010 ST5");
                if (row <= 3) continue;
                Counts group = switch (fields[17]) {
                    case "SuSie" -> susie;
                    case "Wakefield" -> wakefield;
                    default -> throw new IOException("Unknown fine-mapping method at ST5 row " + row);
                };
                group.accept(row,fields,out);
            }
        }
        if (row != 43325) throw new IOException("Incomplete R010 ST5 worksheet");
    }

    private static double logP(String value) throws IOException {
        return value.equals("Inf") ? Double.POSITIVE_INFINITY : AnalysisFileSupport.number(value,"-log10(P)");
    }

    private static final class Counts {
        final String method, stage;
        int rows, concordant, jointOnly, magnitudeOnly, both, other, marginalInf, jointInf;

        Counts(String method, String stage) {
            this.method = method;
            this.stage = stage;
        }

        void accept(int row, String[] fields, VariantScoreAnalysis.TableWriter out) throws IOException {
            // Column E (hg38) is blank for 18 rows. Preserve those and all reported numeric strings.
            for (int i = 0; i < fields.length; i++)
                if (i != 4 && fields[i].isEmpty()) throw new IOException("Missing " + HEADER[i] + " at ST5 row " + row);
            rows++;
            double m = logP(fields[12]), j = logP(fields[15]);
            if (Double.isInfinite(m)) marginalInf++;
            if (Double.isInfinite(j)) jointInf++;
            Object[] record = new Object[OUTPUT.length];
            record[0] = row;
            System.arraycopy(fields,0,record,1,fields.length);
            record[19] = stage;
            if (method.equals("SuSie")) {
                var test = JointLeadSelection.review(AnalysisFileSupport.number(fields[10],"beta_marginal"),m,
                        AnalysisFileSupport.number(fields[13],"beta_joint"),j);
                record[20] = test.marginal();
                record[21] = test.joint();
                record[22] = test.direction();
                record[23] = test.magnitude();
                record[24] = test.keep();
                if (test.keep()) concordant++;
                else if (!test.marginal() || !test.direction()) other++;
                else if (!test.joint() && !test.magnitude()) both++;
                else if (!test.joint()) jointOnly++;
                else magnitudeOnly++;
            } else {
                Arrays.fill(record,20,record.length,"NA");
            }
            out.printRecord(record);
        }

        void write(VariantScoreAnalysis.TableWriter out) throws IOException {
            if (method.equals("SuSie")) {
                out.printRecord(method,stage,rows,concordant,rows-concordant,jointOnly,magnitudeOnly,both,
                        other,marginalInf,jointInf);
            } else {
                out.printRecord(method,stage,rows,"NA","NA","NA","NA","NA","NA",marginalInf,jointInf);
            }
        }
    }
}
