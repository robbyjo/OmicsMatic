/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.Reader;
import java.util.*;
import java.util.regex.Pattern;
import javax.xml.XMLConstants;
import javax.xml.parsers.DocumentBuilderFactory;
import org.w3c.dom.Element;
import org.xml.sax.InputSource;
import org.xml.sax.SAXException;
import org.xml.sax.helpers.DefaultHandler;
import static org.jlinalg.cli.AnalysisFileSupport.input;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Offline R046 lookup of publicly listed original 10x human file locations. */
final class SraPathCli {
    private SraPathCli() {}

    private static final String HELP = """
            srapath locate --input efetch.xml[.gz] [--runs SRR7420400,SRR7420401] --out NEW
              Read NCBI SRA EFetch experiment packages for human studies.
              Report original 10x BAM locations with matching anonymous public metadata.
              Supply comma-separated run accessions to select and order the results.
              No network access, file retrieval, barcode inference or Toolkit installation.
              SKIP3 missing input or no public match. FAIL2 invalid or conflicting records.
              Review runs.tsv and WARNINGS.md. See docs/literature/srapath.md.
            """;
    private static final Pattern RUN = Pattern.compile("[SED]RR[0-9]{6,12}");
    private static final Pattern EXPERIMENT = Pattern.compile("[SED]RX[0-9]{6,12}");
    private static final Pattern FILE = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9_.-]{0,244}[.]bam",
            Pattern.CASE_INSENSITIVE);
    private record Source(String name, String version, long size, String md5, String location) {}
    private record Entry(String experiment, int candidates, List<Source> sources) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            check(args[0].equals("locate"), "Choose locate");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("input","out","runs"));
            return VariantScoreAnalysis.execute("srapath","locate",options,out,err,(dir,m,warnings)->{
                var pin = input(options,"input");
                m.put("input_sha256",pin.sha256());
                m.put("lookup","NCBI SRA EFetch, human, Original 10X Genomics bam file, anonymous HTTPS");
                m.put("study","R046");
                var selected = new LinkedHashSet<String>();
                if (options.containsKey("runs")) {
                    for (String id : options.get("runs").split(",",-1))
                        check(RUN.matcher(id).matches() && selected.add(id),
                                "Use distinct comma-separated run accessions");
                }
                Map<String,Entry> index;
                try (var reader = FollowupSupport.textReader(pin.path())) {
                    index = index(reader);
                }
                pin.check();
                if (selected.isEmpty()) selected.addAll(index.keySet());
                int matches = 0;
                try (var runs = output(dir,"runs.tsv","run","experiment","state","candidates","locations");
                     var locations = output(dir,"locations.tsv","run","experiment","filename","version",
                             "bytes","md5","url")) {
                    for (String id : selected) {
                        Entry e = index.get(id);
                        if (e == null) {
                            runs.printRecord(id,"NA","run-absent",0,0);
                            warnings.add(id + " is absent. Supply the corresponding human EFetch package.");
                            continue;
                        }
                        int n = e.sources.size();
                        String state = e.candidates == 0 ? "no-original-10x-bam"
                                : n == 0 ? "no-public-location" : n < e.candidates ? "partial" : "listed";
                        runs.printRecord(id,e.experiment,state,e.candidates,n);
                        if (e.candidates == 0)
                            warnings.add(id + " has no original 10x BAM label. Check the submission format.");
                        else if (n != e.candidates)
                            warnings.add(id + " has incomplete public location metadata. Check the SRA file listing.");
                        for (Source s : e.sources) {
                            locations.printRecord(id,e.experiment,s.name,s.version,s.size,s.md5,s.location);
                            matches++;
                        }
                    }
                }
                if (matches == 0)
                    throw new VariantScoreAnalysis.Unavailable("No eligible locations. Check the run list and original "
                            + "anonymous 10x BAM metadata in NCBI SRA EFetch");
                m.put("runs",selected.size());
                m.put("locations",matches);
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See srapath --help.");
            return 2;
        }
    }

    private static void check(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private static List<Element> children(Element parent, String tag) {
        var found = new ArrayList<Element>();
        for (var n=parent.getFirstChild(); n != null; n=n.getNextSibling())
            if (n instanceof Element e && e.getTagName().equals(tag)) found.add(e);
        return found;
    }

    private static Element one(Element parent, String tag) {
        var matches = children(parent,tag);
        check(matches.size() == 1, "Expected a single " + tag + " in " + parent.getTagName());
        return matches.get(0);
    }

    private static Map<String,Entry> index(Reader in) throws Exception {
        var factory = DocumentBuilderFactory.newDefaultInstance();
        factory.setFeature(XMLConstants.FEATURE_SECURE_PROCESSING,true);
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl",true);
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD,"");
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA,"");
        factory.setExpandEntityReferences(false);
        var parser = factory.newDocumentBuilder();
        parser.setErrorHandler(new DefaultHandler());
        Element root;
        try {
            root = parser.parse(new InputSource(in)).getDocumentElement();
        } catch (SAXException ex) {
            throw new IOException("Check the XML syntax and remove any document type declaration");
        }
        check(root.getTagName().equals("EXPERIMENT_PACKAGE_SET"),"Supply SRA EFetch experiment package XML");
        var index = new LinkedHashMap<String,Entry>();
        for (Element p : children(root,"EXPERIMENT_PACKAGE")) {
            Element sample = one(one(p,"SAMPLE"),"SAMPLE_NAME");
            check(one(sample,"TAXON_ID").getTextContent().trim().equals("9606"),"Supply only human packages");
            String experiment = one(p,"EXPERIMENT").getAttribute("accession");
            check(EXPERIMENT.matcher(experiment).matches(),"Check the experiment accession");
            for (Element r : children(one(p,"RUN_SET"),"RUN")) {
                String id = r.getAttribute("accession");
                check(RUN.matcher(id).matches() && !index.containsKey(id),"Invalid or duplicate run accession");
                check(one(r,"EXPERIMENT_REF").getAttribute("accession").equals(experiment),
                        "Mismatched experiment for " + id);
                index.put(id,files(id,experiment,one(r,"SRAFiles")));
            }
        }
        check(!index.isEmpty(),"Supply at least one run in EFetch XML");
        return index;
    }

    private static Entry files(String id, String experiment, Element files) {
        var seen = new HashSet<String>();
        var publicFiles = new ArrayList<Source>();
        for (Element f : children(files,"SRAFile")) {
            if (!"Original".equals(f.getAttribute("supertype"))
                    || !"10X Genomics bam file".equalsIgnoreCase(f.getAttribute("semantic_name"))) continue;
            String name = f.getAttribute("filename");
            String version = f.getAttribute("version");
            String md5 = f.getAttribute("md5");
            String size = f.getAttribute("size");
            check(FILE.matcher(name).matches() && version.matches("[1-9][0-9]{0,8}")
                    && size.matches("[1-9][0-9]{0,17}") && md5.matches("[0-9a-fA-F]{32}"),
                    "Invalid original file fields for " + id);
            check(seen.add(name + "." + version),"Duplicate original file version for " + id);
            String url = f.getAttribute("url");
            // Accept only the exact public object named by both fields.
            if (!url.matches("https://sra-pub-src-[0-9]+[.]s3[.]amazonaws[.]com/"
                    + id + "/" + Pattern.quote(name) + "[.]" + version)) continue;
            boolean anonymous = children(f,"Alternatives").stream().anyMatch(a ->
                    a.getAttribute("access_type").equals("anonymous") && a.getAttribute("url").equals(url));
            if (anonymous) publicFiles.add(new Source(name,version,Long.parseLong(size),md5,url));
        }
        return new Entry(experiment,seen.size(),publicFiles);
    }
}
