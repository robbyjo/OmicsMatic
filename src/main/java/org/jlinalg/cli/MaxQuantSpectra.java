/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.xml.XMLConstants;
import javax.xml.parsers.*;
import org.w3c.dom.Element;
import org.xml.sax.SAXException;

/** P144 exported MS2 reporters. The original spectral search and peak assignment precede this step. */
final class MaxQuantSpectra {
    private MaxQuantSpectra() {}

    private static final String[] LABELS = {"126C","127N","127C","128N","128C","129N","129C","130N","130C","131N"};
    private static final String[] FACTORS = {"correctionFactorM2","correctionFactorM1","correctionFactorP1","correctionFactorP2"};
    private static final int[] DEST = {-4,-2,2,4};
    record Profile(double minPif, double[][] response) {}

    static Profile profile(Path source) throws IOException {
        try (var stream = Files.newInputStream(source)) {
            var factory = DocumentBuilderFactory.newDefaultInstance();
            factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl",true);
            factory.setFeature(XMLConstants.FEATURE_SECURE_PROCESSING,true);
            factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD,"");
            factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA,"");
            factory.setXIncludeAware(false);
            factory.setExpandEntityReferences(false);
            Element root = factory.newDocumentBuilder().parse(stream).getDocumentElement();
            if (!root.getTagName().equals("MaxQuantParams")) throw new IOException("Expected MaxQuantParams");
            expect(root,"maxQuantVersion","1.6.14.0");
            expect(root,"lcmsRunType","Reporter ion MS2");
            expect(root,"reporterNormalization","0");
            expect(root,"reporterBasePeakRatio","0");
            expect(root,"reporterFraction","0");
            if (value(root,"reporterMassTolerance")!=0.003)
                throw new IOException("This MS2 profile expects a 0.003 Da tolerance");
            double pif = value(root,"reporterPif");
            if (!(pif>0 && pif<=1)) throw new IOException("Expected an enabled PIF threshold in (0,1]");
            var entries = root.getElementsByTagName("IsobaricLabelInfo");
            if (entries.getLength()!=10) throw new IOException("Expected exactly one ten-channel label set");
            double[][] response = new double[10][10];
            for (int i=0;i<10;i++) {
                var label = (Element)entries.item(i);
                expect(label,"internalLabel","TMT10plex-Lys"+LABELS[i]);
                expect(label,"terminalLabel","TMT10plex-Nter"+LABELS[i]);
                expect(label,"tmtLike","True");
                // Each source column includes even the impurity lost beyond the edges of this plex.
                double total = 100;
                response[i][i] = 100;
                for (int k=0;k<FACTORS.length;k++) {
                    double factor = value(label,FACTORS[k]);
                    if (factor<0 || factor>100) throw new IOException("Invalid impurity percentage");
                    total += factor;
                    int row = i+DEST[k];
                    if (row>=0 && row<10) response[row][i] = factor;
                }
                for (int j=0;j<10;j++) response[j][i] /= total;
            }
            return new Profile(pif,response);
        } catch (SAXException | ParserConfigurationException e) {
            throw new IOException("Invalid or unsupported mqpar.xml",e);
        }
    }

    private static String field(Element root,String name) throws IOException {
        var fields = root.getElementsByTagName(name);
        if (fields.getLength()!=1) throw new IOException("Expected one "+name+" in the supplied XML profile");
        return fields.item(0).getTextContent().strip();
    }

    private static void expect(Element root,String name,String expected) throws IOException {
        if (!field(root,name).equals(expected)) throw new IOException("Expected "+name+" = "+expected);
    }

    private static double value(Element root,String name) throws IOException {
        String s = field(root,name);
        if (s.matches("[0-9]+(?:\\.[0-9]+)?")) {
            double v = Double.parseDouble(s);
            if (Double.isFinite(v)) return v;
        }
        throw new IOException("Invalid profile number "+name);
    }

    record Linked(int peptide,MaxQuantRollup.Signal signal,List<Integer> matches) {}

    static Map<String,Long> calculate(Map<String,Path> files, Path output, List<String> warnings,
                                       Map<String,Object> manifest, Map<Integer,Linked> links) throws IOException {
        Profile profile = profile(files.get("mqpar"));
        manifest.put("minimum_pif",profile.minPif());
        manifest.put("profile","P144 MS2 0.003 Da. Relative impurity by source channel with out-of-panel loss");
        var solver = MaxQuantCorrection.fromEmissions(profile.response());
        Set<Integer> ids = new HashSet<>();
        long unavailable=0, low=0, kept=0, positive=0, singleton=0;
        try (var table = new MaxQuantTable(files.get("msms"));
             var writer = Files.newBufferedWriter(output.resolve("spectra.tsv"));
             var matrix = Files.newBufferedWriter(output.resolve("response.tsv"))) {
            String[] raw = Arrays.copyOf(MaxQuantRollup.NAMES,10);
            table.need("id","Evidence ID","Peptide ID","PIF");
            table.need(raw);
            matrix.write("observed\t"+String.join("\t",LABELS)+"\n");
            for (int i=0;i<10;i++) {
                matrix.write(LABELS[i]);
                for (double v : profile.response()[i]) matrix.write("\t"+v);
                matrix.write("\n");
            }
            writer.write("id\tPeptide ID\tEvidence ID\tPIF\tdecision\t"+
                    String.join("\t",Arrays.copyOfRange(MaxQuantRollup.NAMES,10,20))+"\n");
            while (table.next()) {
                int id = table.id("id"), peptide = table.id("Peptide ID"), evidence = table.id("Evidence ID");
                table.require(ids.add(id),"Duplicate MS/MS id "+id);
                var link = links.computeIfAbsent(evidence,k->new Linked(peptide,new MaxQuantRollup.Signal(),new ArrayList<>()));
                link.matches().add(id);
                table.require(link.peptide()==peptide,"Inconsistent peptide for evidence "+evidence);
                double[] y = table.numbers(raw);
                int active = 0;
                for (double value : y) if (value>0) active++;
                // The P144 export preserves a lone measured channel, including before the PIF filter.
                if (active==1) singleton++;
                double[] x = active==1 ? y.clone() : solver.correct(y);
                String pif = table.get("PIF"), decision;
                if (pif.equals("NaN") || pif.isEmpty()) {
                    decision="MISSING_PIF";
                    unavailable++;
                } else {
                    double v = table.number("PIF");
                    table.require(v<=1,"PIF exceeds 1");
                    if (v<profile.minPif()) {
                        decision="LOW_PIF";
                        low++;
                    } else {
                        decision="KEEP";
                        kept++;
                        var row = new MaxQuantRollup.Signal();
                        boolean signal = false;
                        for (int j=0;j<10;j++) {
                            row.values[j]=y[j];
                            row.values[j+10]=x[j];
                            row.values[j+20]=x[j]>0?1:0;
                            signal |= x[j]>0;
                        }
                        if (signal) positive++;
                        link.signal().add(row);
                    }
                }
                writer.write(id+"\t"+peptide+"\t"+evidence+"\t"+pif+"\t"+decision);
                for (double v : x) writer.write("\t"+v);
                writer.write("\n");
            }
        }
        try (var writer = Files.newBufferedWriter(output.resolve("linked-evidence.tsv"))) {
            writer.write("id\tPeptide ID\t"+String.join("\t",MaxQuantRollup.NAMES)+"\n");
            for (var e : links.entrySet()) {
                writer.write(e.getKey()+"\t"+e.getValue().peptide());
                e.getValue().signal().write(writer);
            }
        }
        if (singleton>0) warnings.add("P144 single-channel rule. Preserved "+singleton+" singly observed spectra before PIF filtering.");
        if (unavailable>0) warnings.add("WARNING. Excluded "+unavailable+" spectra with missing PIF from linked sums.");
        warnings.add("WARNING. Linked sums alone omit matched features without MS/MS IDs. Complete aggregation requires evidence.txt.");
        return Map.of("matches",(long)ids.size(),"evidence_with_links",(long)links.size(),"missing_pif",unavailable,
                "low_pif",low,"passed_pif",kept,"with_signal",positive,"single_channel",singleton);
    }
}
