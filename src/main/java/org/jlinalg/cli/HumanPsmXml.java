/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.function.Consumer;
import java.util.regex.Pattern;
import javax.xml.XMLConstants;
import javax.xml.stream.*;

/** Streaming, single-run reader for the public P032 MSFragger 3.8 interact files. */
final class HumanPsmXml {
    private static final String NS="http://regis-web.systemsbiology.net/pepXML";
    static final String VERSION="MSFragger-3.8";
    private static final Pattern PEPTIDE=Pattern.compile("[A-Z]+");
    private static final Pattern INTEGER=Pattern.compile("[0-9]+");
    private static final Pattern NUMBER=Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");

    record Psm(int index,String spectrum,int scan,int charge,String peptide,List<String> proteins,
               double probability,double hyperscore,double expect,double residual,boolean rejected) {
        Psm { proteins=List.copyOf(proteins); }
    }

    private final String run;
    private final XMLStreamReader xml;
    private final Consumer<Psm> consume;
    private final Set<Integer> scans=new HashSet<>();
    private final List<String> analyses=new ArrayList<>();
    private final Deque<String> path=new ArrayDeque<>();
    private boolean runSeen,searchSeen,databaseSeen,decoySeen,versionSeen;
    private int previous;
    private Query query;

    private static final class Query {
        int index,scan,charge,count;
        String spectrum,peptide;
        boolean result,analysis,rejected;
        double precursor,residual,probability=Double.NaN,hyperscore=Double.NaN,expect=Double.NaN;
        final Set<String> proteins=new LinkedHashSet<>();
        final Set<String> scores=new HashSet<>();
    }

    private HumanPsmXml(String run,XMLStreamReader xml,Consumer<Psm> consume) {
        this.run=run;
        this.xml=xml;
        this.consume=consume;
    }

    static List<String> read(Path file,String run,Consumer<Psm> consume) throws IOException {
        if (run==null || !run.matches("[A-Za-z0-9_-]+")) throw new IOException("Supply the run stem without a path or extension");
        var factory=XMLInputFactory.newDefaultFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD,false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES,false);
        factory.setProperty(XMLConstants.ACCESS_EXTERNAL_DTD,"");
        factory.setXMLResolver((publicId,systemId,base,ns)->{
            throw new XMLStreamException("External XML resources are not allowed");
        });
        try (var reader=FollowupSupport.textReader(file)) {
            var xml=factory.createXMLStreamReader(reader);
            try {
                var parser=new HumanPsmXml(run,xml,consume);
                parser.parse();
                return List.copyOf(parser.analyses);
            }
            finally { xml.close(); }
        } catch (XMLStreamException ex) {
            // The original parser message can include local paths or text from a source record.
            String where=ex.getLocation()==null?"":" at line "+ex.getLocation().getLineNumber();
            throw new IOException("Malformed or unsupported P032 pepXML"+where);
        }
    }

    private IOException invalid(String detail) {
        return new IOException("P032 pepXML line "+xml.getLocation().getLineNumber()+". "+detail);
    }

    private void require(boolean ok,String detail) throws IOException {
        if (!ok) throw invalid(detail);
    }

    private String optional(String name) {
        for (int i=0;i<xml.getAttributeCount();i++) {
            if (!name.equals(xml.getAttributeLocalName(i))) continue;
            String namespace=xml.getAttributeNamespace(i);
            if (namespace==null || namespace.isEmpty()) return xml.getAttributeValue(i);
        }
        return null;
    }

    private String attr(String name) throws IOException {
        String value=optional(name);
        if (value==null || value.isBlank()) throw invalid("Missing "+name);
        return value;
    }

    private void exact(String key,String value) throws IOException {
        if (!value.equals(attr(key))) throw invalid("Expected "+key+" = "+value);
    }

    private static String stem(String file) {
        return file.substring(1+Math.max(file.lastIndexOf('/'),file.lastIndexOf('\\')));
    }

    private int positive(String text,String field) throws IOException {
        if (INTEGER.matcher(text).matches()) {
            try {
                int i=Integer.parseInt(text);
                if (i>0) return i;
            } catch (NumberFormatException ignored) { }
        }
        throw invalid("Expected a positive integer for "+field);
    }

    private double number(String field) throws IOException {
        String text=attr(field);
        if (NUMBER.matcher(text).matches()) {
            double value=Double.parseDouble(text);
            if (Double.isFinite(value)) {
                if (value==0 && new java.math.BigDecimal(text).signum()!=0)
                    throw invalid("Numeric underflow in "+field);
                return value;
            }
        }
        throw invalid("Expected a finite decimal for "+field);
    }

    private void profile() throws IOException {
        require(runSeen && searchSeen && databaseSeen && decoySeen,
                "Expected one run with a single AA search and rev_ decoy prefix");
    }

    private void startQuery() throws IOException {
        profile();
        query=new Query();
        query.index=positive(attr("index"),"index");
        require(query.index>previous,"Spectrum indices must increase");
        previous=query.index;
        query.scan=positive(attr("start_scan"),"start_scan");
        require(query.scan==positive(attr("end_scan"),"end_scan"),"Different start and end scans");
        require(scans.add(query.scan),"Repeated scan within a run");
        query.charge=positive(attr("assumed_charge"),"assumed_charge");
        query.spectrum=attr("spectrum");
        String[] fields=query.spectrum.split("\\.",-1);
        require(fields.length==4 && run.equals(fields[0])
                && query.scan==positive(fields[1],"spectrum start scan")
                && query.scan==positive(fields[2],"spectrum end scan")
                && query.charge==positive(fields[3],"spectrum charge"),
                "Spectrum name disagrees with run, scans or charge");
        query.precursor=number("precursor_neutral_mass");
        require(query.precursor>0,"Expected positive precursor mass");
    }

    private void addProtein() throws IOException {
        String id=attr("protein");
        require(id.chars().noneMatch(c->Character.isWhitespace(c) || Character.isISOControl(c)),
                "Invalid protein identifier");
        require(query.proteins.add(id),"Repeated primary or alternative protein");
    }

    private void hit() throws IOException {
        require(query.peptide==null,"Expected a single top hit");
        exact("hit_rank","1");
        query.peptide=attr("peptide");
        require(PEPTIDE.matcher(query.peptide).matches(),"Expected an uppercase peptide");
        if (optional("num_tot_proteins")!=null)
            query.count=positive(attr("num_tot_proteins"),"num_tot_proteins");
        if (optional("is_rejected")!=null) {
            String flag=attr("is_rejected");
            require(flag.equals("0") || flag.equals("1"),"Expected is_rejected equal to 0 or 1");
            query.rejected=flag.equals("1");
        }
        double calculated=number("calc_neutral_pep_mass");
        require(calculated>0,"Expected positive calculated peptide mass");
        query.residual=query.precursor-calculated-number("massdiff");
        require(Double.isFinite(query.residual),"Nonfinite mass residual");
        addProtein();
    }

    private void score() throws IOException {
        String key=attr("name");
        require(query.scores.add(key),"Repeated search score");
        double n=number("value");
        if ("hyperscore".equals(key)) {
            require(n>=0,"Negative hyperscore");
            query.hyperscore=n;
        } else if ("expect".equals(key)) {
            require(n>=0,"Negative expectation value");
            query.expect=n;
        }
    }

    private void finishQuery() throws IOException {
        require(query.result && query.peptide!=null,"Expected one search result with a top hit");
        require(query.count==0 || query.count==query.proteins.size(),
                "Number of assigned proteins differs from num_tot_proteins");
        require(Double.isFinite(query.probability) && Double.isFinite(query.hyperscore)
                && Double.isFinite(query.expect),"Missing peptideprophet probability, hyperscore or expectation");
        consume.accept(new Psm(query.index,query.spectrum,query.scan,query.charge,query.peptide,
                List.copyOf(query.proteins),query.probability,query.hyperscore,query.expect,query.residual,query.rejected));
        query=null;
    }

    private void inside(String parent) throws IOException {
        if (!parent.equals(path.peek())) throw invalid("Unexpected position of "+xml.getLocalName());
    }

    private void start(String name) throws IOException {
        require(NS.equals(xml.getNamespaceURI()),"Use the pepXML namespace");
        for (int i=0;i<xml.getAttributeCount();i++) {
            String ns=xml.getAttributeNamespace(i);
            require(ns==null || ns.isEmpty() || XMLConstants.W3C_XML_SCHEMA_INSTANCE_NS_URI.equals(ns),
                    "Unsupported attribute namespace");
            require(xml.getAttributeValue(i).indexOf('\ufffd')<0,"Check the UTF-8 encoding");
        }
        switch (name) {
            case "msms_pipeline_analysis" -> require(path.isEmpty(),"Nested pepXML document");
            case "analysis_summary" -> {
                inside("msms_pipeline_analysis");
                String label=attr("analysis");
                require(label.matches("[A-Za-z0-9_.-]+"),"Invalid analysis name");
                analyses.add(label);
            }
            case "dataset_derivation" -> inside("msms_pipeline_analysis");
            case "peptideprophet_summary","interact_summary" -> inside("analysis_summary");
            case "inputfile" -> require("peptideprophet_summary".equals(path.peek())
                    || "interact_summary".equals(path.peek()),"Misplaced inputfile");
            case "msms_run_summary" -> {
                inside("msms_pipeline_analysis");
                require(!runSeen,"Expected a single run");
                String base=stem(attr("base_name"));
                // P032 run headers carry this suffix even when the comment says calibrated spectra.
                require(base.equals(run) || base.equals(run+"_uncalibrated"),"Run name differs from design");
                runSeen=true;
            }
            case "sample_enzyme" -> inside("msms_run_summary");
            case "specificity" -> inside("sample_enzyme");
            case "search_summary" -> {
                inside("msms_run_summary");
                require(!searchSeen,"Expected a single search");
                require(stem(attr("base_name")).equals(run),"Search run name differs from design");
                exact("search_engine","X! Tandem");
                exact("search_engine_version",VERSION);
                if (optional("search_id")!=null) exact("search_id","1");
                searchSeen=true;
            }
            case "search_database" -> {
                inside("search_summary");
                require(!databaseSeen,"Repeated search_database");
                exact("type","AA");
                databaseSeen=true;
            }
            case "enzymatic_search_constraint","aminoacid_modification","terminal_modification" -> inside("search_summary");
            case "parameter" -> {
                if ("search_summary".equals(path.peek())) {
                    String key=attr("name");
                    if ("decoy_prefix".equals(key)) {
                        require(!decoySeen,"Repeated decoy_prefix");
                        exact("value","rev_");
                        decoySeen=true;
                    } else if ("# MSFragger.build".equals(key)) {
                        require(!versionSeen,"Repeated MSFragger build");
                        exact("value",VERSION);
                        versionSeen=true;
                    }
                } else inside("search_score_summary");
            }
            case "spectrum_query" -> {
                inside("msms_run_summary");
                startQuery();
            }
            case "search_result" -> {
                inside("spectrum_query");
                require(!query.result,"Expected one search result");
                if (optional("search_id")!=null) exact("search_id","1");
                query.result=true;
            }
            case "search_hit" -> {
                inside("search_result");
                hit();
            }
            case "alternative_protein" -> {
                inside("search_hit");
                addProtein();
            }
            case "modification_info" -> inside("search_hit");
            case "mod_aminoacid_mass" -> inside("modification_info");
            case "search_score" -> {
                inside("search_hit");
                score();
            }
            case "analysis_result" -> {
                inside("search_hit");
                require(!query.analysis,"Expected a single peptideprophet analysis result");
                exact("analysis","peptideprophet");
                query.analysis=true;
            }
            case "peptideprophet_result" -> {
                inside("analysis_result");
                require(Double.isNaN(query.probability),"Repeated peptideprophet probability");
                query.probability=number("probability");
                require(query.probability>=0 && query.probability<=1,"Probability outside [0,1]");
            }
            case "search_score_summary" -> inside("peptideprophet_result");
            default -> throw invalid("Unsupported element in P032 profile");
        }
        path.push(name);
    }

    private void parse() throws IOException,XMLStreamException {
        while (xml.hasNext()) {
            switch (xml.next()) {
                case XMLStreamConstants.START_ELEMENT -> start(xml.getLocalName());
                case XMLStreamConstants.END_ELEMENT -> {
                    if ("spectrum_query".equals(path.pop())) finishQuery();
                }
                case XMLStreamConstants.DTD,XMLStreamConstants.ENTITY_REFERENCE ->
                        throw invalid("DTD and entity references are not permitted");
                case XMLStreamConstants.CHARACTERS,XMLStreamConstants.CDATA ->
                        require(xml.isWhiteSpace(),"Unexpected text in pepXML");
                default -> { /* Ignore comments and stylesheet instructions. */ }
            }
        }
        profile();
    }
}
