/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import java.util.regex.Pattern;
import javax.xml.XMLConstants;
import javax.xml.transform.*;
import javax.xml.transform.dom.DOMSource;
import javax.xml.transform.stream.StreamResult;
import org.w3c.dom.*;

import static org.jlinalg.cli.AnalysisFileSupport.Pin;

/** Translate recorded Windows or Unix locations without changing experiment order or library pairing. */
final class MaxQuantRelocation {
    private MaxQuantRelocation() {}
    private static final List<String> LIBRARY=List.of("diaPeptidePaths","diaEvidencePaths","diaMsmsPaths");
    private static final Pattern LOCATION=Pattern.compile("(?i)^(?:[a-z]:[/\\\\]|[/\\\\]|[a-z]+://|\\.\\.?[/\\\\]).*");

    record Input(String role, String directory, String file, Element node) {}

    private static List<Element> children(Element root,String tag) {
        List<Element> found=new ArrayList<>();
        for (Node n=root.getFirstChild();n!=null;n=n.getNextSibling())
            if (n instanceof Element e && (tag==null || e.getTagName().equals(tag))) found.add(e);
        return found;
    }
    private static Element only(Element root,String tag) throws IOException {
        var list=children(root,tag);
        if (list.size()!=1) throw new IOException("Expected one "+tag+" in "+root.getTagName());
        return list.get(0);
    }
    private static List<Element> array(Element root,String tag) throws IOException {
        return children(root,tag).isEmpty() ? List.of() : children(only(root,tag),null);
    }
    private static String basename(String path) throws IOException {
        String name=path.substring(Math.max(path.lastIndexOf('/'),path.lastIndexOf('\\'))+1);
        if (name.isBlank() || !name.equals(name.strip()) || name.equals(".") || name.equals("..")
                || name.contains(":") || name.chars().anyMatch(Character::isISOControl))
            throw new IOException("Invalid input filename in mqpar.xml");
        return name;
    }

    static List<Input> inputs(MaxQuantDesign design) throws IOException {
        Element root=design.document().getDocumentElement();
        List<Input> list=new ArrayList<>();
        for (var x:array(root,"filePaths")) list.add(new Input("raw","",basename(x.getTextContent()),x));
        for (var x:array(root,"fastaFiles")) {
            Element f=only(x,"fastaFilePath");
            list.add(new Input("fasta","",basename(f.getTextContent()),f));
        }
        int g=0;
        for (Element group:array(root,"parameterGroups")) {
            List<List<Element>> paths=new ArrayList<>();
            for (String name:LIBRARY) paths.add(array(group,name));
            int sets=paths.get(0).size();
            if (paths.stream().anyMatch(p->p.size()!=sets))
                throw new IOException("Unpaired peptide, evidence and MS/MS libraries in group "+g);
            for (int j=0;j<sets;j++) {
                String folder="group-"+g+"/library-"+(j+1);
                for (int k=0;k<paths.size();k++) {
                    var item=paths.get(k).get(j);
                    if (!item.getTagName().equals("string") || !children(item,null).isEmpty())
                        throw new IOException("Expected one MaxDIA file path per library entry");
                    list.add(new Input(LIBRARY.get(k),folder,basename(item.getTextContent()),item));
                }
            }
            g++;
        }
        var keys=new HashSet<String>();
        for (var x:list) {
            String key=(x.directory().isEmpty()?x.role():x.directory())+"/"+x.file();
            if (!keys.add(key.toLowerCase(Locale.ROOT)))
                throw new IOException("Ambiguous input basename. Use distinct files within each input directory");
        }
        return List.copyOf(list);
    }

    /** Resolve each supplied file once and pin its bytes. Runtime copies isolate vendor scratch files. */
    static final class Plan {
        private final List<Pin> pins=new ArrayList<>();
        private final List<Pin> emptyMembers=new ArrayList<>();
        private final List<Input> inputs;
        private final Map<String,String> options;
        private final boolean hasLibrary;
        Plan(List<Input> inputs, Map<String,String> options) {
            this.inputs=inputs;
            this.options=options;
            hasLibrary=inputs.stream().anyMatch(i->!i.directory().isEmpty());
        }
        void check() throws IOException {
            for (var pin:pins) pin.check();
            for (var pin:emptyMembers) pin.check();
        }
        private static Path directory(Map<String,String> options,String key) throws IOException {
            if (!options.containsKey(key)) throw new VariantScoreAnalysis.Unavailable("Supply --"+key+" with the original inputs");
            Path path=Path.of(FollowupSupport.required(options,key)).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new VariantScoreAnalysis.Unavailable("Restore --"+key+" directory");
            return path.toRealPath();
        }
        private String record(Path file, Path target, boolean folder) throws IOException {
            if (!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS))
                throw new VariantScoreAnalysis.Unavailable("Restore a regular local input file for "+file.getFileName());
            Pin pin;
            var attrs=Files.readAttributes(file,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);
            if (folder && attrs.size()==0) {
                pin=new Pin(file,attrs,FollowupSupport.hash(file));
                pin.check();
                emptyMembers.add(pin);
            } else {
                pin=Pin.read(file);
                pins.add(pin);
            }
            if (target!=null) {
                Files.copy(file,target);
                if (!pin.sha256().equals(FollowupSupport.hash(target))) throw new IOException("Staging checksum mismatch");
            }
            return pin.sha256();
        }
        private void mapOne(Path source,Path target,String label,BufferedWriter hashes) throws IOException {
            if (!Files.isDirectory(source,LinkOption.NOFOLLOW_LINKS)) {
                hashes.write(label+"\t"+record(source,target,false)+"\n");
                return;
            }
            if (!source.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".d") || !label.startsWith("raw/"))
                throw new IOException("Only raw .d inputs may be directories");
            int before=pins.size();
            Files.walkFileTree(source,new SimpleFileVisitor<>() {
                @Override public FileVisitResult preVisitDirectory(Path p,BasicFileAttributes attrs) throws IOException {
                    if (Files.isSymbolicLink(p) || attrs.isOther()) throw new IOException("Use plain .d directories");
                    if (target!=null) Files.createDirectory(target.resolve(source.relativize(p)));
                    return FileVisitResult.CONTINUE;
                }
                @Override public FileVisitResult visitFile(Path p,BasicFileAttributes attrs) throws IOException {
                    Path relative=source.relativize(p);
                    if (relative.toString().chars().anyMatch(Character::isISOControl))
                        throw new IOException("Invalid .d entry");
                    String hash=record(p,target==null?null:target.resolve(relative),true);
                    hashes.write(label+"/"+relative.toString().replace('\\','/')+"\t"+hash+"\n");
                    return FileVisitResult.CONTINUE;
                }
            });
            if (before==pins.size()) throw new IOException("No data in .d directory");
        }

        void prepare(MaxQuantDesign design,Path dir,Path scratch) throws Exception {
            Map<String,Path> roots=new HashMap<>();
            roots.put("raw",directory(options,"raw-dir"));
            roots.put("fasta",directory(options,"fasta-dir"));
            if (hasLibrary) roots.put("library",directory(options,"library-dir"));
            else if (options.containsKey("library-dir"))
                throw new IOException("Omit --library-dir for a design without library triples");
            List<Path> relocated=new ArrayList<>();
            try (var hashes=Files.newBufferedWriter(dir.resolve("inputs.tsv"))) {
                hashes.write("input\tsha256\n");
                for (var x:inputs) {
                    String kind=x.directory().isEmpty()?x.role():"library";
                    Path base=roots.get(kind);
                    Path relative=Path.of(x.directory()).resolve(x.file());
                    Path source=base.resolve(relative).normalize();
                    if (!source.startsWith(base) || !Files.exists(source))
                        throw new VariantScoreAnalysis.Unavailable("Restore "+relative+" under --"+kind+"-dir");
                    if (!source.toRealPath().startsWith(base) || Files.isSymbolicLink(source))
                        throw new IOException("Input escapes its directory or is a link");
                    if (dir.toRealPath().startsWith(source.toRealPath()))
                        throw new IOException("Use an output location outside input bundles");
                    Path copy=scratch==null?null:scratch.resolve(kind).resolve(relative);
                    if (copy!=null) Files.createDirectories(copy.getParent());
                    mapOne(source,copy,kind+"/"+relative.toString().replace('\\','/'),hashes);
                    relocated.add(source);
                    x.node().setTextContent(copy==null ? source.toString() : copy.toAbsolutePath().toString());
                }
            }
            Element root=design.document().getDocumentElement();
            for (String name:List.of("fixedCombinedFolder","fixedSearchFolder")) {
                if (!children(root,name).isEmpty()) only(root,name).setTextContent("");
            }
            Set<Node> allowed=Collections.newSetFromMap(new IdentityHashMap<>());
            for (Input x:inputs) allowed.add(x.node());
            guard(root,allowed);
            if (scratch!=null) save(design,scratch.resolve("mqpar.xml"));
            for (int i=0;i<inputs.size();i++) inputs.get(i).node().setTextContent(relocated.get(i).toString());
            Path output=Path.of(options.get("out")).toAbsolutePath().normalize();
            if (!children(root,"fixedCombinedFolder").isEmpty())
                only(root,"fixedCombinedFolder").setTextContent(output.resolve("combined").toString());
            if (!children(root,"fixedSearchFolder").isEmpty())
                only(root,"fixedSearchFolder").setTextContent(output.resolve("search").toString());
            save(design,dir.resolve("mqpar.xml"));
        }
    }

    private static void guard(Element e,Set<Node> allowed) throws IOException {
        if (allowed.contains(e)) return;
        var children=children(e,null);
        if (e.getTagName().endsWith("Paths") && !e.getTextContent().isBlank()) {
            for (Node n=e.getFirstChild();n!=null;n=n.getNextSibling()) {
                if (n.getNodeType()==Node.COMMENT_NODE || allowed.contains(n)) continue;
                if (!n.getTextContent().isBlank())
                    throw new IOException("Unsupported location in "+e.getTagName()+". Resolve it before relocation");
            }
        }
        if (!children.isEmpty()) {
            for (Element c:children) guard(c,allowed);
            return;
        }
        String v=e.getTextContent().strip();
        String tag=e.getTagName();
        if (v.isEmpty() || tag.endsWith("ParseRule")) return;
        if (LOCATION.matcher(v).matches() || tag.endsWith("Folder") || tag.endsWith("Path") ||
                (tag.endsWith("File") && !Set.of("true","false").contains(v.toLowerCase(Locale.ROOT))))
            throw new IOException("Additional location in "+tag+". Resolve unsupported files or plugins before relocation");
    }

    private static void save(MaxQuantDesign design, Path path) throws Exception {
        var factory=TransformerFactory.newDefaultInstance();
        factory.setFeature(XMLConstants.FEATURE_SECURE_PROCESSING,true);
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD,"");
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_STYLESHEET,"");
        var writer=factory.newTransformer();
        writer.setOutputProperty(OutputKeys.ENCODING,"UTF-8");
        try (var out=Files.newOutputStream(path,StandardOpenOption.CREATE_NEW)) {
            writer.transform(new DOMSource(design.document()),new StreamResult(out));
        }
        var actual=MaxQuantDesign.read(path);
        if (!actual.runs().equals(design.runs()) || !actual.groups().equals(design.groups())
                || !actual.fasta().equals(design.fasta()) || !actual.settings().equals(design.settings())
                || !actual.version().equals(design.version()) || actual.threads()!=design.threads())
            throw new IOException("Rewritten design did not preserve all experiment and group assignments");
    }
}
