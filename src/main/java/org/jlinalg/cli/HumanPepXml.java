/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.xml.stream.*;
import static org.jlinalg.cli.HumanPrecursorSearch.*;

/** Strict input profile for original single-run PXD083610 MSFragger 4.1 pepXML. */
final class HumanPepXml {
    private static final String NS="http://regis-web.systemsbiology.net/pepXML";
    private final Map<String,String> params=new HashMap<>();
    private final List<Query> queries=new ArrayList<>();
    private final Set<String> definitions=new HashSet<>();
    private final Set<String> once=new HashSet<>();
    private final Deque<String> path=new ArrayDeque<>();
    private final Map<String,Object> manifest;
    private XMLStreamReader xml;
    private Query query;
    private Hit hit;
    private boolean modification,validated;

    private HumanPepXml(Map<String,Object> manifest) { this.manifest=manifest; }

    static List<Query> read(Path file,Map<String,Object> manifest) throws IOException,XMLStreamException {
        XMLInputFactory f=XMLInputFactory.newFactory();
        f.setProperty(XMLInputFactory.SUPPORT_DTD,false);
        f.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES,false);
        HumanPepXml parser=new HumanPepXml(manifest);
        try (var r=FollowupSupport.textReader(file)) {
            parser.xml=f.createXMLStreamReader(r);
            try { parser.parse(); }
            finally { parser.xml.close(); }
        }
        return parser.queries;
    }

    private String attr(String name) {
        String value=xml.getAttributeValue(null,name);
        check(value!=null,"Missing "+name+" in "+xml.getLocalName());
        return value;
    }

    private double number(String name) {
        double x=Double.parseDouble(attr(name));
        check(Double.isFinite(x),"Nonfinite "+name);
        return x;
    }

    private void expect(String name,String value) {
        check(attr(name).equals(value),"Unsupported "+name+" in "+xml.getLocalName());
    }

    private void require(String name,String value) {
        check(value.equals(params.get(name)),"Expected PXD083610 setting "+name+" = "+value);
    }

    private void profile() {
        check(once.containsAll(List.of("specificity","enzymatic_search_constraint","search_database"))
                && definitions.equals(Set.of("C","M","N-term")),"Incomplete search definitions");
        require("decoy_prefix","rev_");
        require("precursor_mass_lower","-20.0");
        require("precursor_mass_upper","20.0");
        require("precursor_mass_units","1");
        require("calibrate_mass","2");
        require("isotope_error","0/1/2");
        require("mass_offsets","0.0");
        require("search_enzyme_cut_1","KR");
        require("search_enzyme_nocut_1","");
        require("search_enzyme_sense_1","C");
        require("num_enzyme_termini","2");
        require("allowed_missed_cleavage_1","2");
        require("clip_nTerm_M","1");
        require("max_variable_mods_per_peptide","3");
        require("max_variable_mods_combinations","5000");
        require("digest_min_length","7");
        require("digest_max_length","50");
        require("digest_mass_range","500.0 5000.0");
        require("variable_mod_01","15.9949 M 3");
        require("variable_mod_02","42.0106 [^ 1");
        require("add_C_cysteine","57.02146");
        require("output_report_topN","1");
        for (var e:params.entrySet()) {
            String key=e.getKey();
            if (key.matches("variable_mod_\\d+") && !Set.of("variable_mod_01","variable_mod_02").contains(key))
                check(e.getValue().isBlank(),"Unexpected variable modification "+key);
            if (key.startsWith("add_") && !key.equals("add_C_cysteine"))
                check(Double.parseDouble(e.getValue())==0,"Unexpected fixed modification "+key);
        }
        validated=true;
    }

    private void definition(String tag) {
        String key=tag.equals("terminal_modification")?"N-term":attr("aminoacid");
        check(definitions.add(key),"Duplicate modification "+key);
        switch (key) {
            case "C" -> {
                expect("variable","N");
                check(number("massdiff")==57.02146 && number("mass")==160.03065,"Unexpected fixed C");
            }
            case "M" -> {
                expect("variable","Y");
                check(number("massdiff")==15.9949 && number("mass")==147.0354,"Unexpected variable M");
            }
            case "N-term" -> {
                expect("variable","Y"); expect("protein_terminus","Y"); expect("terminus","N");
                check(number("massdiff")==42.0106 && number("mass")==43.018425,"Unexpected N-terminal modification");
            }
            default -> throw new IllegalArgumentException("Unexpected modification "+key);
        }
    }

    private void startHit() {
        check(query.hit==null,"Multiple hits for "+query.index);
        expect("hit_rank","1");
        expect("num_tol_term","2");
        expect("is_rejected","0");
        query.hit=hit=new Hit(attr("peptide"),attr("protein"));
        hit.declared=positive(attr("num_tot_proteins"),"num_tot_proteins");
        hit.matched=Integer.parseInt(attr("num_matched_ions"));
        hit.total=positive(attr("tot_num_ions"),"tot_num_ions");
        hit.reported=number("calc_neutral_pep_mass");
        hit.massdiff=number("massdiff");
        check(hit.reported>0 && hit.matched>=0,"Invalid reported mass or ion count");
        check(hit.missed<=2 && hit.missed==Integer.parseInt(attr("num_missed_cleavages")),
                "Inconsistent missed cleavages at query "+query.index);
        modification=false;
    }

    private void site() {
        int j=positive(attr("position"),"modification position");
        check(j<=hit.peptide.length() && hit.modified.add(j),"Invalid or duplicate modification site");
        double value=number("mass");
        char c=hit.peptide.charAt(j-1);
        if (c=='M' && value==147.0354) {
            hit.oxidations++;
            hit.calculated+=OX;
        } else check(c=='C' && value==160.03065,"Unexpected modification at "+j);
    }

    private void endHit() {
        check(hit.scores.keySet().containsAll(List.of("hyperscore","nextscore","expect")) &&
                hit.scores.get("expect")>=0,"Missing or invalid score");
        check(hit.alternatives.size()+1==hit.declared,"Protein count mismatch at "+query.index);
        check(hit.oxidations+hit.acetyl<=3,"Variable modification count exceeds three");
        for (int j=0;j<hit.peptide.length();j++)
            if (hit.peptide.charAt(j)=='C') check(hit.modified.contains(j+1),"Missing fixed C mass");
    }

    private void parent(String name) {
        check(name.equals(path.peek()),"Unexpected "+xml.getLocalName()+" in "+path.peek());
    }
    private void single(String container) {
        parent(container);
        check(once.add(xml.getLocalName()),"Expected single "+xml.getLocalName());
    }

    private void begin(String tag) {
        check(NS.equals(xml.getNamespaceURI()),"Expected pepXML namespace");
        switch (tag) {
            case "msms_pipeline_analysis" -> check(path.isEmpty(),"Nested pepXML root");
            case "msms_run_summary" -> single("msms_pipeline_analysis");
            case "sample_enzyme" -> { single("msms_run_summary"); expect("name","stricttrypsin"); }
            case "specificity" -> {
                single("sample_enzyme"); expect("cut","KR"); expect("no_cut",""); expect("sense","C");
            }
            case "search_summary" -> {
                single("msms_run_summary");
                expect("precursor_mass_type","monoisotopic");
                expect("search_engine_version","MSFragger-4.1");
                expect("search_engine","X! Tandem");
                manifest.put("search_engine",attr("search_engine"));
                manifest.put("search_engine_version",attr("search_engine_version"));
            }
            case "search_database" -> { single("search_summary"); expect("type","AA"); }
            case "enzymatic_search_constraint" -> {
                single("search_summary"); expect("min_number_termini","2"); expect("max_num_internal_cleavages","2");
            }
            case "aminoacid_modification","terminal_modification" -> { parent("search_summary"); definition(tag); }
            case "parameter" -> {
                parent("search_summary");
                check(params.putIfAbsent(attr("name"),attr("value"))==null,"Duplicate parameter "+attr("name"));
            }
            case "spectrum_query" -> {
                parent("msms_run_summary");
                check(validated,"Search settings must precede spectra");
                query=new Query(attr("index"),attr("spectrum"),attr("assumed_charge"),attr("precursor_neutral_mass"));
                query.uncalibrated=attr("uncalibrated_precursor_neutral_mass");
                measured(query.uncalibrated);
            }
            case "search_result" -> {
                parent("spectrum_query");
                check(query.hit==null,"Duplicate search result");
            }
            case "search_hit" -> { parent("search_result"); startHit(); }
            case "alternative_protein" -> {
                parent("search_hit");
                String p=field(attr("protein"),"alternative protein");
                check(!p.equals(hit.protein) && hit.alternatives.add(p),"Repeated protein "+p);
            }
            case "modification_info" -> {
                parent("search_hit");
                check(!modification && xml.getAttributeValue(null,"mod_cterm_mass")==null,
                        "Duplicate or unsupported modification information");
                modification=true;
                if (xml.getAttributeValue(null,"mod_nterm_mass")!=null) {
                    check(number("mod_nterm_mass")==43.018425,"Unexpected N-terminal mass");
                    hit.acetyl=1;
                    hit.calculated+=AC;
                }
            }
            case "mod_aminoacid_mass" -> { parent("modification_info"); site(); }
            case "search_score" -> {
                parent("search_hit");
                String key=field(attr("name"),"score");
                check(hit.scores.putIfAbsent(key,number("value"))==null,"Duplicate score "+key);
            }
            default -> throw new IllegalArgumentException("Unexpected pepXML element "+tag+" (supply original engine output)");
        }
        path.push(tag);
    }

    private void parse() throws XMLStreamException {
        while (xml.hasNext()) {
            int event=xml.next();
            if (event==XMLStreamConstants.START_ELEMENT) begin(xml.getLocalName());
            else if (event==XMLStreamConstants.END_ELEMENT) {
                switch (path.pop()) {
                    case "search_summary" -> profile();
                    case "search_hit" -> endHit();
                    case "search_result" -> check(query.hit!=null,"Missing hit");
                    case "spectrum_query" -> {
                        check(query.hit!=null,"Missing search result");
                        queries.add(query);
                    }
                }
            } else if (event==XMLStreamConstants.DTD || event==XMLStreamConstants.ENTITY_REFERENCE)
                throw new IllegalArgumentException("DTD and entity declarations are forbidden");
            else if (event==XMLStreamConstants.CHARACTERS && !xml.isWhiteSpace())
                throw new IllegalArgumentException("Unexpected pepXML text");
        }
        check(validated && !queries.isEmpty(),"Missing search settings or spectra");
    }
}
