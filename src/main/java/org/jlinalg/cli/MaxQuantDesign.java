/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import javax.xml.XMLConstants;
import javax.xml.parsers.*;
import org.w3c.dom.*;
import org.xml.sax.SAXException;
import org.xml.sax.helpers.DefaultHandler;

/** Preserve the source DOM for rebasing. Only basenames belong in the design summary. */
record MaxQuantDesign(Document document, String version, int threads, List<Run> runs,
                      List<Group> groups, List<String> fasta, Map<String,String> settings) {
    record Run(String file, String stem, String experiment, int fraction, int group, boolean ptm, String reference) {}
    record Group(String type, int lfq, int minRatios, int multiplicity, int channels,
                 String enzymes, String variableMods, String fixedMods) {}

    private static final int LIMIT=8*1024*1024;
    private static final Pattern DEVICE=Pattern.compile("(?i)(CON|NUL|AUX|PRN|COM[1-9]|LPT[1-9])(?:\\..*)?");
    private static final Pattern DECIMAL=Pattern.compile("(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static MaxQuantDesign read(Path file) throws IOException {
        Document doc=parse(file);
        Element root=doc.getDocumentElement();
        if (!root.getTagName().equals("MaxQuantParams") || root.getNamespaceURI()!=null)
            throw new IOException("Expected MaxQuantParams");
        String version=value(root,"maxQuantVersion");
        if (!version.matches("[0-9]+(?:\\.[0-9]+){2,3}"))
            throw new IOException("Invalid maxQuantVersion");
        int threads=number(root,"numThreads",1);

        Map<String,String> settings=new LinkedHashMap<>();
        for (String key:List.of("matchBetweenRuns","ibaq","ibaqChargeNormalization")) {
            Element element=direct(root,key,key.equals("ibaqChargeNormalization"));
            if (element==null) continue;
            String flag=scalar(element,key);
            bool(flag,key);
            settings.put(key,flag);
        }
        for (String key:List.of("quantMode","minPepLen")) {
            String text=value(root,key);
            integer(text,key,key.equals("quantMode") ? 0 : 1,Integer.MAX_VALUE);
            settings.put(key,text);
        }
        for (String key:List.of("peptideFdr","proteinFdr","siteFdr")) {
            String text=value(root,key);
            double x=DECIMAL.matcher(text).matches() ? Double.parseDouble(text) : Double.NaN;
            if (!(x>0 && x<=1)) throw new IOException("Require "+key+" in (0,1]");
            settings.put(key,text);
        }

        List<String> fasta=new ArrayList<>();
        Set<String> databases=new TreeSet<>(String.CASE_INSENSITIVE_ORDER);
        for (Element info:array(root,"fastaFiles","FastaFileInfo")) {
            String name=basename(value(info,"fastaFilePath"));
            if (!databases.add(name)) throw new IOException("Duplicate FASTA basename");
            fasta.add(name);
        }
        if (fasta.isEmpty()) throw new IOException("Require at least one FASTA file");

        List<Group> groups=new ArrayList<>();
        for (Element group:array(root,"parameterGroups","parameterGroup")) {
            groups.add(new Group(value(group,"lcmsRunType"),number(group,"lfqMode",0),
                    number(group,"lfqMinRatioCount",1),number(group,"multiplicity",1),
                    array(group,"isobaricLabels","IsobaricLabelInfo").size(),join(group,"enzymes"),
                    join(group,"variableModifications"),join(group,"fixedModifications")));
        }
        if (groups.isEmpty()) throw new IOException("Require at least one parameter group");

        List<Element> paths=array(root,"filePaths","string");
        int n=paths.size();
        if (n==0) throw new IOException("Require at least one raw file");
        var experiments=aligned(root,"experiments","string",n);
        var fractions=aligned(root,"fractions","short",n);
        var indices=aligned(root,"paramGroupIndices","int",n);
        var ptms=aligned(root,"ptms","boolean",n);
        var references=aligned(root,"referenceChannel","string",n);
        List<Run> runs=new ArrayList<>();
        Set<String> stems=new TreeSet<>(String.CASE_INSENSITIVE_ORDER);
        for (int i=0;i<n;i++) {
            String name=basename(scalar(paths.get(i),"filePaths"));
            int dot=name.lastIndexOf('.');
            if (dot<=0) throw new IOException("Require a raw basename and extension");
            String stem=name.substring(0,dot);
            if (stem.isBlank() || stem.equals(".") || stem.equals("..") || !stems.add(stem))
                throw new IOException("Duplicate or invalid raw stem");
            int fraction=integer(fractions.get(i),"fractions",1,Short.MAX_VALUE);
            int group=integer(indices.get(i),"paramGroupIndices",0,groups.size()-1);
            runs.add(new Run(name,stem,experiments.get(i),fraction,group,bool(ptms.get(i),"ptms"),references.get(i)));
        }
        return new MaxQuantDesign(doc,version,threads,List.copyOf(runs),List.copyOf(groups),
                List.copyOf(fasta),Collections.unmodifiableMap(settings));
    }

    private static Document parse(Path file) throws IOException {
        byte[] bytes;
        try (var stream=Files.newInputStream(file)) {
            bytes=stream.readNBytes(LIMIT+1);
        } catch (IOException ex) {
            throw new IOException("Cannot read mqpar.xml. Check input permissions");
        }
        if (bytes.length>LIMIT) throw new IOException("mqpar.xml exceeds 8 MiB");
        try {
            var factory=DocumentBuilderFactory.newDefaultNSInstance();
            factory.setFeature(XMLConstants.FEATURE_SECURE_PROCESSING,true);
            factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl",true);
            factory.setFeature("http://xml.org/sax/features/external-general-entities",false);
            factory.setFeature("http://xml.org/sax/features/external-parameter-entities",false);
            factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD,"");
            factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA,"");
            factory.setAttribute("jdk.xml.maxElementDepth","64");
            factory.setXIncludeAware(false);
            factory.setExpandEntityReferences(false);
            var parser=factory.newDocumentBuilder();
            parser.setErrorHandler(new DefaultHandler());
            parser.setEntityResolver((publicId,systemId)->{throw new SAXException("External resources disabled");});
            return parser.parse(new ByteArrayInputStream(bytes));
        } catch (ParserConfigurationException | SAXException | IllegalArgumentException | IOException ex) {
            throw new IOException("Invalid or unsupported mqpar.xml. Use plain MaxQuant XML without DTDs or external entities");
        }
    }

    // Match direct children only. The full document contains other sections with repeated field names.
    private static Element direct(Element parent,String key,boolean optional) throws IOException {
        Element found=null;
        for (Node n=parent.getFirstChild();n!=null;n=n.getNextSibling()) {
            if (n instanceof Element e && key.equals(e.getTagName())) {
                if (found!=null || e.getNamespaceURI()!=null) throw new IOException("Duplicate or namespaced "+key);
                found=e;
            }
        }
        if (found==null && !optional) throw new IOException("Missing "+key+" in mqpar.xml");
        return found;
    }

    private static List<Element> array(Element parent,String key,String item) throws IOException {
        Element array=direct(parent,key,false);
        var result=new ArrayList<Element>();
        for (Node n=array.getFirstChild();n!=null;n=n.getNextSibling()) {
            if (n instanceof Element e) {
                if (!item.equals(e.getTagName()) || e.getNamespaceURI()!=null)
                    throw new IOException("Expected "+item+" entries in "+key);
                result.add(e);
            } else if (n instanceof Text && !n.getTextContent().isBlank()) {
                throw new IOException("Unexpected text in "+key);
            }
        }
        return result;
    }

    private static String scalar(Element element,String key) throws IOException {
        for (Node n=element.getFirstChild();n!=null;n=n.getNextSibling())
            if (n instanceof Element) throw new IOException("Expected a single value in "+key);
        String text=element.getTextContent();
        if (text.length()>4096 || text.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Overlong or multiline value in "+key);
        return text;
    }

    private static String value(Element parent,String key) throws IOException {
        String text=scalar(direct(parent,key,false),key);
        if (text.isBlank()) throw new IOException("Missing value in "+key);
        return text;
    }

    private static List<String> aligned(Element root,String key,String item,int size) throws IOException {
        var list=array(root,key,item);
        if (list.size()!=size) throw new IOException("Align "+key+" with filePaths");
        var values=new ArrayList<String>(size);
        for (Element element:list) {
            String text=scalar(element,key);
            if (text.contains("\\") || text.startsWith("/") || text.matches("[A-Za-z]:/.*"))
                throw new IOException("Remove paths from "+key);
            values.add(text);
        }
        return values;
    }

    private static String join(Element group,String key) throws IOException {
        StringJoiner names=new StringJoiner(";");
        for (Element item:array(group,key,"string")) names.add(scalar(item,key));
        return names.toString();
    }

    private static int number(Element element,String key,int min) throws IOException {
        return integer(value(element,key),key,min,Integer.MAX_VALUE);
    }

    private static int integer(String text,String key,int min,int max) throws IOException {
        try {
            if (text.matches("[0-9]+")) {
                int x=Integer.parseInt(text);
                if (x>=min && x<=max) return x;
            }
        } catch (NumberFormatException ignored) {
            // Do not include input values or private paths in errors.
        }
        throw new IOException("Require "+key+" in ["+min+","+max+"]");
    }

    private static boolean bool(String value,String key) throws IOException {
        if (value.equalsIgnoreCase("true")) return true;
        if (value.equalsIgnoreCase("false")) return false;
        throw new IOException("Expected true or false in "+key);
    }

    private static String basename(String path) throws IOException {
        String name=path.substring(1+Math.max(path.lastIndexOf('/'),path.lastIndexOf('\\')));
        if (name.isBlank() || !name.equals(name.strip()) || name.endsWith(".") || name.length()>255
                || name.matches(".*[<>:\"|?*].*") || DEVICE.matcher(name).matches())
            throw new IOException("Unsafe or missing raw or FASTA basename");
        return name;
    }
}
