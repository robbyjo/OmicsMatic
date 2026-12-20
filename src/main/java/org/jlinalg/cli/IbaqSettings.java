/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.w3c.dom.*;

import static org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.VariantScoreAnalysis.Unavailable;

/** Check a paired MaxQuant design and parameter export before using their iBAQ settings. */
final class IbaqSettings {
    private static final Set<String> MODS=Set.of("Oxidation (M)","Acetyl (Protein N-term)");
    private final Pin xml, parameters;
    private final String assignment, charge;
    private final Map<String,String> runs=new HashMap<>();
    private final Set<String> seen=new HashSet<>();
    private final List<String> warnings;

    private IbaqSettings(Pin xml,Pin parameters,String assignment,String charge,List<String> warnings) {
        this.xml=xml;
        this.parameters=parameters;
        this.assignment=assignment;
        this.charge=charge;
        this.warnings=warnings;
    }

    String assignment() {return assignment;}
    String charge() {return charge;}

    static IbaqSettings read(Map<String,String> options,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        if (options.getOrDefault("mqpar","").isBlank() || options.getOrDefault("parameters","").isBlank())
            throw new IOException("Supply both --mqpar and --parameters from the same analysis");
        Pin xml=pin(options,"mqpar"), parameters=pin(options,"parameters");
        MaxQuantDesign d=MaxQuantDesign.read(xml.path());
        if (!Boolean.parseBoolean(d.settings().get("ibaq")))
            throw new IOException("Use an iBAQ-enabled design and its matching exports");
        String assignment=switch (d.settings().get("quantMode")) {
            case "1" -> "razor";
            case "2" -> "unique";
            default -> throw new IOException("Use Razor or Unique peptide assignment in mqpar.xml");
        };
        String normalization=d.settings().get("ibaqChargeNormalization");
        if (normalization==null)
            throw new IOException("Missing ibaqChargeNormalization in mqpar.xml. Verify the charge rule before using manual options");
        String charge=Boolean.parseBoolean(normalization) ? "ge2-or-one" : "all";
        if (!assignment.equals(options.getOrDefault("assignment",assignment)))
            throw new IOException("--assignment disagrees with mqpar.xml. Omit it or use "+assignment);
        if (!charge.equals(options.getOrDefault("charge",charge)))
            throw new IOException("--charge disagrees with mqpar.xml. Omit it or use "+charge);

        Element root=d.document().getDocumentElement();
        validateDesign(d,root);
        String logFit=flag(root,"ibaqLogFit",null);
        // The shared verifier checks the version, FDRs, matching and quantification fields.
        // With no summary it only validates the parameter table and writes no output.
        var verified=new HashMap<String,Object>();
        try {
            MaxQuantExports.compare(d,parameters.path(),null,null,verified,warnings);
            checkRestrictions(parameters.path(),logFit);
        } catch (FileSystemException ex) {
            throw new IOException("Cannot read parameters.txt. Check access to the original export");
        }
        var settings=new IbaqSettings(xml,parameters,assignment,charge,warnings);
        for (var run:d.runs()) {
            String sample=run.experiment();
            if (run.ptm() || !run.reference().isEmpty() || sample.isBlank() || !sample.equals(sample.strip())
                    || sample.equals("TOTAL") || sample.equals("Protein IDs") || sample.equals("protein_id"))
                throw new IOException("Use named, non-PTM experiments without reference channels. Check mqpar.xml");
            settings.runs.put(run.stem(),sample);
        }
        settings.checkFiles();
        manifest.put("mqpar_sha256",xml.sha256());
        manifest.put("parameters_sha256",parameters.sha256());
        manifest.put("parameters_checked",verified.get("parameters_checked"));
        manifest.put("maxquant_version",d.version());
        manifest.put("design_runs",settings.runs.size());
        manifest.put("ibaq_charge_normalization",Boolean.parseBoolean(normalization));
        manifest.put("ibaq_log_fit",Boolean.parseBoolean(logFit));
        warnings.add("Settings from mqpar.xml and parameters.txt select --assignment "+assignment+
                " and --charge "+charge+". Review the evidence and reported values. No calibration curve was fitted.");
        return settings;
    }

    private static Pin pin(Map<String,String> options,String key) throws IOException {
        try {
            return AnalysisFileSupport.input(options,key);
        } catch (Unavailable ex) {
            throw new Unavailable("Restore the original file supplied with --"+key);
        } catch (IOException | InvalidPathException ex) {
            throw new IOException("Check the path and nonempty, readable file supplied with --"+key);
        }
    }

    void checkRun(String raw,String experiment) throws IOException {
        String expected=runs.get(raw);
        if (expected==null || !expected.equals(experiment))
            throw new IOException("Evidence Raw file and Experiment must match the exact raw stem and experiment in mqpar.xml");
        seen.add(raw);
    }

    private void checkFiles() throws IOException {
        try {
            xml.check();
            parameters.check();
        } catch (IOException ex) {
            throw new IOException("Settings changed during analysis. Restore the original paired files and retry");
        }
    }

    void check() throws IOException {
        checkFiles();
        int missing=runs.size()-seen.size();
        if (missing!=0)
            warnings.add("INCOMPLETE. "+missing+" raw runs from mqpar.xml lack evidence rows. Check for empty runs "+
                    "or an incomplete export before using reconstructed quantities.");
    }

    private static void validateDesign(MaxQuantDesign d,Element root) throws IOException {
        if (d.groups().size()!=1) throw new IOException("Use a single label-free MaxQuant parameter group");
        var group=d.groups().get(0);
        if (!group.type().equals("Standard") || group.multiplicity()!=1 || group.channels()!=0)
            throw new IOException("Use a Standard label-free design with multiplicity one and no isobaric labels");
        flag(root,"restrictProteinQuantification","True");
        flag(root,"useCounterparts","False");
        for (String key:List.of("customProteinQuantification","separateLfq","splitProteinGroupsByTaxonomy",
                "ionCountIntensities")) flag(root,key,"False");
        var mods=new ArrayList<String>();
        Element list=child(root,"restrictMods");
        for (Node n=list.getFirstChild();n!=null;n=n.getNextSibling()) {
            if (n instanceof Element e) {
                if (!e.getTagName().equals("string") || e.getNamespaceURI()!=null || hasElements(e))
                    throw new IOException("Check restrictMods entries in mqpar.xml");
                mods.add(e.getTextContent());
            } else if (n instanceof Text && !n.getTextContent().isBlank())
                throw new IOException("Check restrictMods in mqpar.xml");
        }
        checkMods(mods);
        Element g=child(child(root,"parameterGroups"),"parameterGroup");
        flag(g,"timsIsobaricLabels","False");
        Element labels=child(g,"neucodeLabels");
        if (!child(g,"labelMods").getTextContent().isBlank() || hasElements(labels) || !labels.getTextContent().isBlank())
            throw new IOException("Label modifications and NeuCode labels are unsupported. Supply a label-free export");
    }

    private static void checkRestrictions(Path file,String logFit) throws IOException {
        var values=new TreeMap<String,String>(String.CASE_INSENSITIVE_ORDER);
        try (var reader=FollowupSupport.textReader(file)) {
            reader.readLine();
            for (String line;(line=reader.readLine())!=null;) {
                int tab=line.indexOf('\t');
                if (tab<1) throw new IOException("Check the original parameters.txt export");
                values.put(line.substring(0,tab),line.substring(tab+1));
            }
        }
        for (String key:List.of("Use only unmodified peptides and","Discard unmodified counterpart peptides"))
            if (!"True".equalsIgnoreCase(values.get(key))) throw new IOException("Require "+key+" set to True in parameters.txt");
        if (!logFit.equalsIgnoreCase(values.get("iBAQ log fit"))
                || !"False".equalsIgnoreCase(values.get("Separate LFQ in parameter groups")))
            throw new IOException("Check iBAQ log fit and separate LFQ settings in parameters.txt against mqpar.xml");
        checkMods(Arrays.asList(values.getOrDefault("Modifications included in protein quantification","").split(";",-1)));
    }

    private static void checkMods(List<String> mods) throws IOException {
        if (mods.size()!=MODS.size() || !mods.containsAll(MODS))
            throw new IOException("Require exactly Oxidation (M) and Acetyl (Protein N-term) in the quantification restrictions");
    }

    private static boolean hasElements(Element e) {
        for (Node n=e.getFirstChild();n!=null;n=n.getNextSibling()) if (n instanceof Element) return true;
        return false;
    }

    private static Element child(Element parent,String key) throws IOException {
        Element found=null;
        for (Node n=parent.getFirstChild();n!=null;n=n.getNextSibling()) {
            if (n instanceof Element e && key.equals(e.getTagName())) {
                if (found!=null || e.getNamespaceURI()!=null) throw new IOException("Duplicate or namespaced "+key);
                found=e;
            }
        }
        if (found==null) throw new IOException("Missing "+key+" in mqpar.xml");
        return found;
    }

    private static String flag(Element parent,String key,String required) throws IOException {
        Element e=child(parent,key);
        String value=e.getTextContent();
        if (hasElements(e) || (!value.equalsIgnoreCase("True") && !value.equalsIgnoreCase("False")))
            throw new IOException("Expected a Boolean for "+key+" in mqpar.xml");
        if (required!=null && !value.equalsIgnoreCase(required))
            throw new IOException("Require "+key+" set to "+required+" in mqpar.xml");
        return value;
    }
}
