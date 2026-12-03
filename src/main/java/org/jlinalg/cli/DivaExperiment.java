/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import javax.xml.XMLConstants;
import javax.xml.parsers.DocumentBuilderFactory;
import org.w3c.dom.Element;

/** Saved per-tube populations in an exported BD FACSDiva experiment. */
final class DivaExperiment {
    record Gate(String path, String parent, String type, boolean enabled, long count, Element definition) {}
    record Tube(String specimen, String name, String filename, Map<String,Gate> gates) {}
    final String name, version;
    final List<Tube> tubes;

    DivaExperiment(Path path) throws Exception {
        var factory = DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD, "");
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA, "");
        Element root = factory.newDocumentBuilder().parse(path.toFile()).getDocumentElement();
        if (!root.getTagName().equals("bdfacs")) throw new IOException("Expected a bdfacs experiment export");
        version = clean(root.getAttribute("version"));
        Element experiment = only(root,"experiment");
        name = clean(experiment.getAttribute("name"));
        var result = new ArrayList<Tube>();
        var ids = new HashSet<List<String>>();
        for (Element s : children(experiment,"specimen")) {
            String specimen = clean(s.getAttribute("name"));
            for (Element t : children(s,"tube")) {
                String tube = clean(t.getAttribute("name"));
                if (!ids.add(List.of(specimen,tube))) throw new IOException("Ambiguous tube in specimen " + specimen);
                String file = clean(only(t,"data_filename").getTextContent());
                var gates = new LinkedHashMap<String,Gate>();
                for (Element g : children(only(t,"gates"),"gate")) {
                    String full = clean(g.getAttribute("fullname"));
                    String type = clean(g.getAttribute("type"));
                    var parents = children(g,"parent");
                    if (parents.size()>1) throw new IOException("Multiple parents for " + full);
                    String parent = parents.isEmpty() ? "" : clean(parents.get(0).getTextContent());
                    String leaf = clean(only(g,"name").getTextContent());
                    String expected = parent.isEmpty() ? leaf : parent+"\\"+leaf;
                    if (!expected.equals(full) || leaf.contains("\\") ||
                            (parent.isEmpty() && !(full.equals("All Events") && type.equals("EventSource_Classifier"))))
                        throw new IOException("Invalid population hierarchy at " + full);
                    long count = Long.parseLong(only(g,"num_events").getTextContent().strip());
                    String enabled = only(g,"enabled").getTextContent().strip();
                    if (count<0 || !Set.of("true","false").contains(enabled)) throw new IOException("Invalid count or enabled flag for " + full);
                    var gate = new Gate(full,parent,type,Boolean.parseBoolean(enabled),count,g);
                    if (gates.putIfAbsent(full,gate)!=null) throw new IOException("Duplicate gate " + full);
                }
                if (!gates.containsKey("All Events")) throw new IOException("Missing All Events in tube " + tube);
                for (Gate g : gates.values()) {
                    if (g.parent.isEmpty()) continue;
                    Gate parent = gates.get(g.parent);
                    if (parent==null || g.count>parent.count) throw new IOException("Missing parent or inconsistent count for " + g.path);
                }
                result.add(new Tube(specimen,tube,file,Collections.unmodifiableMap(gates)));
            }
        }
        if (result.isEmpty()) throw new IOException("Experiment contains no tube populations");
        tubes=List.copyOf(result);
    }

    Tube select(String specimen,String name) throws IOException {
        return tubes.stream().filter(t -> t.specimen.equals(specimen) && t.name.equals(name))
                .findFirst().orElseThrow(() -> new IOException("No tube " + name + " in specimen " + specimen));
    }

    static String percent(long count,long denominator) {
        return denominator==0 ? "NA" : Double.toString(100.0*count/denominator);
    }
    private static String clean(String s) throws IOException {
        if (s.isBlank() || s.chars().anyMatch(Character::isISOControl)) throw new IOException("Empty name or control character in experiment");
        return s;
    }
    static List<Element> children(Element element,String name) {
        var result=new ArrayList<Element>();
        for (var n=element.getFirstChild();n!=null;n=n.getNextSibling())
            if (n instanceof Element e && e.getTagName().equals(name)) result.add(e);
        return result;
    }
    static Element only(Element element,String name) throws IOException {
        var nodes=children(element,name);
        if (nodes.size()!=1) throw new IOException("Expected one " + name + " in " + element.getTagName());
        return nodes.get(0);
    }
}
