/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.xml.stream.*;

/** Read identification evidence without loading large pepXML/protXML documents into memory. */
final class ProphetXml {
    record Summary(String root, List<String> runs, long queries, long hits, long probabilities,
                   long groups, long proteins, boolean peptideModel, boolean otherValidation) {}

    static Summary inspect(Path file) throws Exception {
        XMLInputFactory factory=XMLInputFactory.newFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD,false);
        factory.setProperty("javax.xml.stream.isSupportingExternalEntities",false);
        String root="";
        List<String> runs=new ArrayList<>();
        long queries=0,hits=0,probabilities=0,groups=0,proteins=0;
        boolean peptideModel=false, otherValidation=false;
        try (var stream=new BufferedInputStream(Files.newInputStream(file))) {
            XMLStreamReader reader=factory.createXMLStreamReader(stream);
            try {
                while (reader.hasNext()) {
                    if (reader.next()!=XMLStreamConstants.START_ELEMENT) continue;
                    String name=reader.getLocalName();
                    if (root.isEmpty()) root=name;
                    switch (name) {
                        case "msms_run_summary" -> runs.add(Objects.toString(reader.getAttributeValue(null,"base_name"),""));
                        case "spectrum_query" -> queries++;
                        case "search_hit" -> hits++;
                        case "analysis_summary" -> {
                            String analysis=Objects.toString(reader.getAttributeValue(null,"analysis"),"").toLowerCase(Locale.ROOT);
                            if (analysis.equals("peptideprophet")) peptideModel=true;
                            if (Set.of("percolator","interprophet","iprophet").contains(analysis)) otherValidation=true;
                        }
                        case "percolator_result","interprophet_result" -> otherValidation=true;
                        case "peptideprophet_result" -> { probability(reader); probabilities++; }
                        case "protein_group" -> { probability(reader); groups++; }
                        case "protein" -> {
                            if (root.equals("protein_summary")) { probability(reader); proteins++; }
                        }
                        default -> { }
                    }
                }
            } finally { reader.close(); }
        }
        return new Summary(root,List.copyOf(runs),queries,hits,probabilities,groups,proteins,peptideModel,otherValidation);
    }

    private static void probability(XMLStreamReader reader) throws IOException {
        String text=reader.getAttributeValue(null,"probability");
        try {
            double value=Double.parseDouble(Objects.toString(text,""));
            if (Double.isFinite(value) && value>=0 && value<=1) return;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid " + reader.getLocalName() + " probability: " + text);
    }
}
