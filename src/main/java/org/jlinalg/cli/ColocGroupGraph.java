/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;

/** One tissue. A shared GWAS signal can connect QTLs only in the joint graph. */
final class ColocGroupGraph {
    enum Kind { E, PC, GWAS }
    record Node(String id, String cluster, Kind kind) {
        static Node qtl(String phenotype, int index) throws IOException {
            int e = phenotype.indexOf("_e_"), pc = phenotype.indexOf("_pc");
            if (phenotype.contains("-") || phenotype.contains("_cs_") || phenotype.startsWith("gwas_")
                    || (e < 0) == (pc < 0) || Math.max(e,pc) == 0 || Math.max(e,pc) + 3 >= phenotype.length())
                throw new IOException("Expected a cluster followed by _e_GENE or _pcINDEX in " + phenotype);
            return new Node(phenotype + "_cs_" + index, phenotype.substring(0,Math.max(e,pc)),
                    e > 0 ? Kind.E : Kind.PC);
        }

        static Node gwas(String study, String cluster, int index) throws IOException {
            if (study.contains("-") || study.contains("_cluster_") || study.contains("_cs_"))
                throw new IOException("Ambiguous GWAS identifier " + study);
            return new Node("gwas_" + study + "_cluster_" + cluster + "_cs_" + index, cluster, Kind.GWAS);
        }
    }

    private static final class Components {
        // Iterative union by size keeps memory proportional to the number of distinct credible sets.
        private static final class Root {
            Root parent = this;
            int size = 1;

            Root find() {
                Root r = this;
                while (r.parent != r) {
                    r.parent = r.parent.parent;
                    r = r.parent;
                }
                return r;
            }
        }

        private final Map<Node,Root> nodes = new LinkedHashMap<>();

        Root add(Node n) {
            return nodes.computeIfAbsent(n, ignored -> new Root()).find();
        }

        void link(Node left, Node right) {
            Root a = add(left), b = add(right);
            if (a == b) return;
            if (a.size < b.size) {
                Root tmp = a;
                a = b;
                b = tmp;
            }
            b.parent = a;
            a.size += b.size;
        }

        Collection<List<Node>> groups() {
            Map<Root,List<Node>> groups = new LinkedHashMap<>();
            nodes.forEach((n,r) -> groups.computeIfAbsent(r.find(), k -> new ArrayList<>()).add(n));
            for (var group : groups.values()) group.sort(Comparator.comparing(Node::id));
            return groups.values();
        }
    }

    private static final class Variants {
        final Set<String> ids = new HashSet<>();
        double max = -1;
        String lead;
        int ties;

        void add(String id, double pip) {
            ids.add(id);
            if (pip > max) {
                max = pip;
                lead = id;
                ties = 1;
            } else if (pip == max) ties++;
        }
    }

    final String tissue;
    private final Components joint = new Components(), qtl = new Components();
    private final Map<Node,Variants> sets = new HashMap<>();
    private final boolean withVariants;
    long pairs, acceptedPairs, comparisons, acceptedComparisons, variants;

    ColocGroupGraph(String tissue, boolean withVariants) {
        this.tissue = tissue;
        this.withVariants = withVariants;
    }

    void variant(Node node, String id, double pip) throws IOException {
        if (id.contains(";")) throw new IOException("Ambiguous variant ID containing a semicolon");
        sets.computeIfAbsent(node,k -> new Variants()).add(id,pip);
        qtl.add(node);
        variants++;
    }

    void checkSet(Node n) throws IOException {
        if (withVariants && !sets.containsKey(n))
            throw new IOException("Missing SuSiE credible set " + n.id + " in " + tissue);
    }

    void comparison(Node gwas, Node phenotype, boolean accepted) throws IOException {
        checkSet(phenotype);
        comparisons++;
        if (accepted) {
            joint.link(gwas,phenotype);
            acceptedComparisons++;
        }
    }

    void pair(Node left, Node right, boolean accepted) throws IOException {
        if (!left.cluster.equals(right.cluster)) throw new IOException("Pair spans different clusters");
        if (left.equals(right)) throw new IOException("A credible set cannot be paired with itself");
        checkSet(left);
        checkSet(right);
        pairs++;
        if (accepted) {
            joint.link(left,right);
            if (withVariants) qtl.link(left,right);
            acceptedPairs++;
        }
    }

    Collection<List<Node>> qtlComponents() { return qtl.groups(); }

    void write(TableWriter groups, TableWriter qtls, TableWriter audit) throws IOException {
        var components = joint.groups();
        for (List<Node> members : components) writeGroup(groups,members,false);
        var qtlComponents = qtlComponents();
        for (List<Node> members : qtlComponents) writeGroup(qtls,members,true);
        audit.printRecord(tissue,comparisons,acceptedComparisons,pairs,acceptedPairs,components.size(),
                withVariants ? variants : "NA",withVariants ? sets.size() : "NA",
                withVariants ? qtlComponents.size() : "NA",
                withVariants ? sets.values().stream().filter(s -> s.ties > 1).count() : "NA");
    }

    private void writeGroup(TableWriter writer, List<Node> members, boolean variantsRequested) throws IOException {
        int e = 0, pc = 0, gwas = 0;
        StringJoiner id = new StringJoiner("-");
        Set<String> leads = new TreeSet<>(), all = new TreeSet<>();
        for (Node node : members) {
            id.add(node.id);
            switch (node.kind) {
                case E -> e++;
                case PC -> pc++;
                case GWAS -> gwas++;
            }
            if (variantsRequested) {
                Variants set = sets.get(node);
                leads.add(set.lead);
                all.addAll(set.ids);
            }
        }
        String cluster = members.get(0).cluster;
        if (variantsRequested)
            writer.printRecord(tissue,id.toString(),cluster,e,pc,String.join(";",leads),String.join(";",all));
        else writer.printRecord(tissue,id.toString(),cluster,gwas,e,pc);
    }
}
