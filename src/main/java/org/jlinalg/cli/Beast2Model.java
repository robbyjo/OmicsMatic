/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.xml.XMLConstants;
import javax.xml.parsers.*;
import org.w3c.dom.*;
import org.xml.sax.*;

final class Beast2Model {
    record LogFile(String path, int every) {}
    record Model(long chainLength, List<LogFile> logs) {}
    private Beast2Model() {}

    static Document document(Path path) throws Exception {
        var f=DocumentBuilderFactory.newInstance();
        f.setFeature(XMLConstants.FEATURE_SECURE_PROCESSING,true);
        f.setFeature("http://apache.org/xml/features/disallow-doctype-decl",true);
        f.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD,"");
        f.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA,"");
        f.setXIncludeAware(false);
        f.setExpandEntityReferences(false);
        var builder=f.newDocumentBuilder();
        builder.setErrorHandler(new org.xml.sax.helpers.DefaultHandler() {
            @Override public void fatalError(SAXParseException e) throws SAXException { throw e; }
            @Override public void error(SAXParseException e) throws SAXException { throw e; }
        });
        return builder.parse(path.toFile());
    }

    private static String input(Element element,String name,String fallback) throws IOException {
        String value=element.hasAttribute(name)?element.getAttribute(name):null;
        for(Node n=element.getFirstChild();n!=null;n=n.getNextSibling()) if(n instanceof Element e &&
                (e.getTagName().equals(name) || e.getAttribute("name").equals(name))) {
            if(value!=null) throw new IOException("Repeated XML "+name+" setting");
            value=e.hasAttribute("value")?e.getAttribute("value"):e.getTextContent().strip();
        }
        return value==null?fallback:value;
    }

    static String relativePath(String value) throws IOException {
        if(value.contains("\\") || value.contains(":") || value.contains("$(") || value.startsWith("/") || value.isBlank())
            throw new IOException("Use a relative logger fileName inside the new output directory: "+value);
        for(String part:value.split("/",-1)) if(part.isBlank() || part.equals(".") || part.equals(".."))
            throw new IOException("Invalid relative logger fileName: "+value);
        return value;
    }

    private static String treeName(Element logger) throws IOException {
        String name="tree";
        var ids=new ArrayList<String>();
        ids.addAll(Arrays.asList(logger.getAttribute("log").split("\\s+")));
        for(Node n=logger.getFirstChild();n!=null;n=n.getNextSibling()) if(n instanceof Element e) {
            ids.add(e.getAttribute("idref"));
            ids.add(e.getAttribute("id"));
        }
        for(String id:ids) {
            int at=id.indexOf(".t:");
            if(at>0) name=id.substring(at+3);
        }
        if(name.contains("/") || name.contains("\\") || name.contains(":") || name.equals(".."))
            throw new IOException("Use a simple tree identifier for the $(tree) logger filename");
        return name;
    }

    static Model inspect(Path xml,long seed,String release) throws Exception {
        Document doc=document(xml);
        Element root=doc.getDocumentElement();
        if(!root.getTagName().equals("beast")) throw new IOException("Supply a self-contained BEAST 2 XML analysis");
        NodeList runs=doc.getElementsByTagName("run");
        if(runs.getLength()!=1) throw new IOException("Expected one BEAST core MCMC run in the input XML");
        Element run=(Element)runs.item(0);
        if(!Set.of("MCMC","beast.core.MCMC").contains(run.getAttribute("spec")))
            throw new IOException("This operation runs a standard BEAST 2 core MCMC XML");
        long chain=Long.parseLong(input(run,"chainLength",""));
        if(chain<=0) throw new IOException("Set a positive chainLength in the supplied MCMC XML");

        Map<String,Element> byId=new HashMap<>();
        NodeList nodes=root.getElementsByTagName("*");
        for(int i=0;i<nodes.getLength();i++) {
            Element e=(Element)nodes.item(i);
            if(e.hasAttribute("id")) byId.put(e.getAttribute("id"),e);
            if(e.getTagName().equals("include") || e.getTagName().endsWith(":include"))
                throw new IOException("Supply one self-contained XML with its alignment and model locally defined");
        }
        var files=new ArrayList<LogFile>();
        var paths=new HashSet<String>();
        var activeLoggers=Collections.newSetFromMap(new IdentityHashMap<Element,Boolean>());
        for(Node n=run.getFirstChild();n!=null;n=n.getNextSibling()) if(n instanceof Element e &&
                (e.getTagName().equals("logger") || e.getAttribute("name").equals("logger"))) {
            if(e.hasAttribute("idref")) {
                e=byId.get(e.getAttribute("idref"));
                if(e==null) throw new IOException("Missing XML logger idref");
            }
            activeLoggers.add(e);
            String template=input(e,"fileName","");
            if(template.isEmpty()) continue;
            String base=xml.getFileName().toString();
            int dot=base.lastIndexOf('.');
            if(dot>=0) base=base.substring(0,dot);
            String path=template.replace("$(filebase)",base);
            if(release.equals("2.6.7")) path=path.replace("$(seed)",Long.toString(seed));
            if(path.contains("$(tree)")) path=path.replace("$(tree)",treeName(e));
            relativePath(release.equals("2.6.0")?path.replace("$(seed)","seed"):path);
            int every=Integer.parseInt(input(e,"logEvery","1"));
            if(every<=0) throw new IOException("Set a positive logEvery for "+path);
            if(!paths.add(path)) throw new IOException("Two MCMC loggers would write "+path);
            files.add(new LogFile(path,every));
        }
        // Uninspected file parameters can point outside the working directory, including via plate expansion.
        for(int i=0;i<nodes.getLength();i++) {
            Element e=(Element)nodes.item(i);
            if(e.hasAttribute("fileName") && !activeLoggers.contains(e) ||
                    (e.getTagName().equals("fileName") || e.getAttribute("name").equals("fileName")) && !activeLoggers.contains(e.getParentNode()))
                throw new IOException("Use self-contained core MCMC XML with fileName inputs only on explicit file loggers");
        }
        if(files.isEmpty()) throw new IOException("Add a file logger for a scalar trace or sampled trees; stdout alone cannot verify the posterior run");
        return new Model(chain,List.copyOf(files));
    }
}
