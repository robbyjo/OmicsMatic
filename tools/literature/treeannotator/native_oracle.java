/* Calls the unmodified BEAST2 package on independently read posterior and annotated trees. */
import beast.app.treeannotator.CladeSystem;
import beast.evolution.tree.Node;
import beast.evolution.tree.Tree;
import beast.math.statistic.DiscreteStatistics;
import beast.util.NexusParser;
import java.io.*;
import java.nio.file.*;
import java.util.*;

class NativeOracle {
    private static List<Tree> read(String s) throws Exception {
        NexusParser parser = new NexusParser();
        parser.parseFile(new File(s));
        return parser.trees;
    }
    private static String members(Node node) {
        List<String> names = new ArrayList<>();
        if (node.isLeaf()) names.add(node.getID());
        else for (Node leaf : node.getAllLeafNodes()) names.add(leaf.getID());
        Collections.sort(names);
        return String.join("\u001f", names);
    }
    private static String fields(Object value) {
        if (value instanceof Object[]) {
            Object[] array = (Object[])value;
            return array[0] + "," + array[1];
        }
        return value == null ? "" : value.toString();
    }
    public static void main(String[] args) throws Exception {
        Path out = Paths.get(args[3]);
        List<Tree> trees = read(args[0]);
        int burn = trees.size() * Integer.parseInt(args[2]) / 100;
        CladeSystem system = new CladeSystem();
        system.setProcessSA(false);
        Map<String,List<Double>> heights = new TreeMap<>();
        for (Tree tree : trees.subList(burn, trees.size())) {
            system.add(tree, false);
            for (Node n : tree.getNodesAsArray()) heights.computeIfAbsent(members(n), k -> new ArrayList<>()).add(n.getHeight());
        }
        system.calculateCladeCredibilities(trees.size()-burn);
        try (PrintWriter w = new PrintWriter(out.resolve("direct-scores.tsv").toFile(), "UTF-8")) {
            for (int i=burn; i<trees.size(); i++)
                w.println((i+1) + "\t" + system.getLogCladeCredibility(trees.get(i).getRoot(), null));
        }
        try (PrintWriter w = new PrintWriter(out.resolve("direct-clades.tsv").toFile(), "UTF-8")) {
            for (Map.Entry<String,List<Double>> e : heights.entrySet()) {
                double[] values = e.getValue().stream().mapToDouble(x -> x).toArray();
                double mean = DiscreteStatistics.mean(values), median = DiscreteStatistics.median(values);
                Arrays.sort(values);
                int width = (int)Math.round(values.length * .95);
                int best = 0;
                for (int i=1; i+width<=values.length; i++)
                    if (values[i+width-1]-values[i] < values[best+width-1]-values[best]) best=i;
                w.println(String.join("\t",e.getKey(),Integer.toString(values.length),Double.toString(mean),
                        Double.toString(median),Double.toString(values[best]),Double.toString(values[best+width-1]),
                        Double.toString(values[0]),Double.toString(values[values.length-1])));
            }
        }
        Tree target = read(args[1]).get(0);
        Map<String, List<Double>> ca = new TreeMap<>();
        for (Node n : target.getNodesAsArray()) ca.put(members(n), new ArrayList<>());
        for (Tree tree : trees.subList(burn, trees.size())) {
            Map<String,Node> leaves = new HashMap<>();
            for (Node n : tree.getExternalNodes()) leaves.put(n.getID(), n);
            for (Map.Entry<String,List<Double>> group : ca.entrySet()) {
                String[] tips = group.getKey().split("\u001f");
                Node common = leaves.get(tips[0]);
                for (int i=1; i<tips.length; i++) {
                    Set<Node> visited = new HashSet<>();
                    for (Node n=common; n!=null; n=n.getParent()) visited.add(n);
                    common = leaves.get(tips[i]);
                    while (!visited.contains(common)) common=common.getParent();
                }
                group.getValue().add(common.getHeight());
            }
        }
        try (PrintWriter w = new PrintWriter(out.resolve("direct-ca-draws.tsv").toFile(), "UTF-8")) {
            for (Map.Entry<String,List<Double>> e : ca.entrySet()) {
                w.print(e.getKey());
                for (double v : e.getValue()) w.print("\t" + v);
                w.println();
            }
        }
        try (PrintWriter w = new PrintWriter(out.resolve("direct-target.tsv").toFile(), "UTF-8")) {
            Tree annotated = target;
            w.println("members\tparent\tlength\tposterior\theight\theight_median\theight_95%_HPD\theight_range"
                    + "\tCAheight_mean\tCAheight_median\tCAheight_95%_HPD\tCAheight_range");
            for (Node node : annotated.getNodesAsArray()) {
                StringBuilder row = new StringBuilder(members(node) + "\t" + (node.isRoot() ? "" : members(node.getParent())) + "\t" + node.getLength());
                for (String key : new String[]{"posterior","height","height_median","height_95%_HPD","height_range",
                        "CAheight_mean","CAheight_median","CAheight_95%_HPD","CAheight_range"})
                    row.append('\t').append(fields(node.getMetaData(key)));
                w.println(row);
            }
        }
    }
}
