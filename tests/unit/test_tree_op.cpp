// Unit tests for the tree helpers in tree_op.cpp / evo_tree.cpp.
//
// The tree-string functions deserve the most attention: tree search uses them
// to decide whether two candidate topologies are the same, so a change in
// their behaviour silently changes which trees get explored.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <fstream>
#include <set>
#include <string>
#include <vector>

#include "tree_op.hpp"

namespace {

std::string data_path(const std::string& name){
    return std::string(CNETA_TEST_DATA_DIR) + "/" + name;
}

const int NS = 3;        // tumour regions in the fixture
const int NLEAF = NS + 1;  // plus the normal sample

}  // namespace

TEST_CASE("get_tree_height returns the largest node time", "[tree_op]"){
    std::vector<double> node_times{0.0, 3.5, 1.25, 7.0, 2.0};

    REQUIRE_THAT(get_tree_height(node_times),
                 Catch::Matchers::WithinRel(7.0, 1e-12));
}

TEST_CASE("get_total_time discounts the last sampling time", "[tree_op]"){
    // Height measured to the last sample, minus how long after the first
    // sample that last one was taken.
    std::vector<double> node_times{0.0, 3.5, 7.0};

    REQUIRE_THAT(get_total_time(node_times, 2.0),
                 Catch::Matchers::WithinRel(5.0, 1e-12));
    REQUIRE_THAT(get_total_time(node_times, 0.0),
                 Catch::Matchers::WithinRel(7.0, 1e-12));
}

TEST_CASE("get_first_sample finds the earliest sampled region", "[tree_op]"){
    // tobs holds times relative to the first sample, so the first sample is
    // the entry equal to zero.
    REQUIRE(get_first_sample(std::vector<double>{0.0, 4.0, 4.0}) == 0);
    REQUIRE(get_first_sample(std::vector<double>{4.0, 0.0, 2.0}) == 1);

    // No zero entry means no first sample could be identified.
    REQUIRE(get_first_sample(std::vector<double>{1.0, 4.0, 2.0}) == -1);
}

TEST_CASE("read_tree_info loads the fixture tree", "[tree_op]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    REQUIRE(tree.nleaf == NLEAF);
    // A rooted binary tree on n leaves has 2n-2 edges.
    REQUIRE(tree.edges.size() == static_cast<size_t>(2 * NLEAF - 2));
    // ... and 2n-1 nodes.
    REQUIRE(tree.nodes.size() == static_cast<size_t>(2 * NLEAF - 1));
}

TEST_CASE("is_blen_valid rejects negative branch lengths", "[tree_op]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    SECTION("the fixture tree is valid as read"){
        REQUIRE(is_blen_valid(tree));
    }

    SECTION("flipping one branch negative makes it invalid"){
        tree.edges[0].length = -1.0;
        REQUIRE_FALSE(is_blen_valid(tree));
    }
}

TEST_CASE("edge lengths agree with node times", "[tree_op]"){
    // Every edge must span exactly the time between the nodes it connects.
    // Optimisation updates times and lengths separately, so this consistency
    // is worth stating explicitly.
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    std::vector<double> times = tree.get_node_times();

    for(const auto& e : tree.edges){
        const double span = times[e.end] - times[e.start];
        INFO("edge " << e.start << " -> " << e.end);
        REQUIRE_THAT(e.length, Catch::Matchers::WithinAbs(span, 1e-9));
    }
}

TEST_CASE("tree strings ignore the order edges are listed in", "[tree_op]"){
    // tiny-tree-shuffled.txt holds exactly the same topology and branch
    // lengths as tiny-tree.txt, with the edge rows in a different order.
    //
    // Note it is order_tree_string_uniq() that supplies the invariance:
    // create_tree_string_uniq() emits the root's two children in whatever
    // order they were stored, so the two must be used together. That pairing
    // is the contract tree search relies on.
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    evo_tree shuffled = read_tree_info(data_path("tiny-tree-shuffled.txt"), NS);

    REQUIRE(order_tree_string_uniq(create_tree_string_uniq(tree))
            == order_tree_string_uniq(create_tree_string_uniq(shuffled)));
}

TEST_CASE("different topologies give different tree strings", "[tree_op]"){
    // Without this, tree search could treat two genuinely distinct
    // topologies as already-visited and skip one.
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    evo_tree other = read_tree_info(data_path("tiny-tree-alt.txt"), NS);

    REQUIRE(order_tree_string_uniq(create_tree_string_uniq(tree))
            != order_tree_string_uniq(create_tree_string_uniq(other)));
}

// The next three cases guard against a fixed bug: order_tree_string_uniq()
// used to sort before skipping the empty string left by the trailing ':'.
// Sorting moves that empty string to the front, so the loop dropped the
// lexicographically largest node instead, leaving a leading ':', one node
// short, and losing another node on every further pass.
TEST_CASE("order_tree_string_uniq is idempotent", "[tree_op]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    const std::string once = order_tree_string_uniq(create_tree_string_uniq(tree));
    REQUIRE(order_tree_string_uniq(once) == once);
}

TEST_CASE("canonical tree strings keep every node", "[tree_op]"){
    // One entry per node: tips 1-4, root 5 with its children in order, then
    // the two inner nodes, named after the tips below them.
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    REQUIRE(order_tree_string_uniq(create_tree_string_uniq(tree))
            == "1:2:3:4:5;4;7:n_1-3;1;3:n_2-[n_1-3];2;n_1-3:");
}

TEST_CASE("canonical tree strings contain no empty component", "[tree_op]"){
    // A leading ':' or a '::' is an empty component, which is what the bug
    // left in place of the node it dropped.
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    const std::string canonical =
        order_tree_string_uniq(create_tree_string_uniq(tree));

    INFO("canonical string: " << canonical);
    REQUIRE_FALSE(canonical.empty());
    REQUIRE(canonical.front() != ':');
    REQUIRE(canonical.find("::") == std::string::npos);
}

// --------------------------------------------------------------------------
// Copying a tree, and the neighbour lists used by NNI
// --------------------------------------------------------------------------
//
// generate_neighbors() gives each node a list of Neighbor objects, which the
// node frees in its destructor. A copy of a tree must not share them, or both
// trees free the same objects.

namespace {

size_t count_neighbours(const evo_tree& tree){
    size_t n = 0;
    for(const auto& node : tree.nodes) n += node.neighbors.size();
    return n;
}

// True if every neighbour points at a node of this tree.
bool neighbours_point_into(const evo_tree& tree){
    std::set<const Node*> own;
    for(const auto& node : tree.nodes) own.insert(&node);
    for(const auto& node : tree.nodes){
        for(const Neighbor* nei : node.neighbors){
            if(own.count(nei->node) == 0) return false;
        }
    }
    return true;
}

}  // namespace

TEST_CASE("assigning a tree does not share its neighbours", "[evo_tree]"){
    evo_tree source = read_tree_info(data_path("tiny-tree.txt"), NS);
    source.generate_neighbors();
    const size_t built = count_neighbours(source);
    REQUIRE(built > 0);

    // The target has neighbours of its own, like a kept tree that tree
    // search overwrites with a better one.
    evo_tree target = read_tree_info(data_path("tiny-tree-alt.txt"), NS);
    target.generate_neighbors();
    REQUIRE(create_tree_string_uniq(target) != create_tree_string_uniq(source));

    target = source;

    // The tree is copied; the neighbours are not. The source keeps its own.
    REQUIRE(create_tree_string_uniq(target) == create_tree_string_uniq(source));
    REQUIRE(count_neighbours(target) == 0);
    REQUIRE(count_neighbours(source) == built);
    REQUIRE(neighbours_point_into(source));

    // The target can build its own again.
    target.generate_neighbors();
    REQUIRE(count_neighbours(target) == built);
    REQUIRE(neighbours_point_into(target));
}

TEST_CASE("copying a tree does not copy its neighbours", "[evo_tree]"){
    evo_tree source = read_tree_info(data_path("tiny-tree.txt"), NS);
    source.generate_neighbors();

    evo_tree copy(source);

    REQUIRE(create_tree_string_uniq(copy) == create_tree_string_uniq(source));
    REQUIRE(count_neighbours(copy) == 0);
    REQUIRE(count_neighbours(source) > 0);
}

TEST_CASE("assigning a tree to itself changes nothing", "[evo_tree]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    tree.generate_neighbors();
    const std::string before = create_tree_string_uniq(tree);
    const size_t built = count_neighbours(tree);

    evo_tree& same = tree;
    tree = same;

    REQUIRE(create_tree_string_uniq(tree) == before);
    REQUIRE(count_neighbours(tree) == built);
    REQUIRE(neighbours_point_into(tree));
}

TEST_CASE("delete_neighbors empties every node, and they can be rebuilt", "[evo_tree]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    tree.generate_neighbors();
    const size_t built = count_neighbours(tree);
    REQUIRE(built > 0);

    tree.delete_neighbors();
    REQUIRE(count_neighbours(tree) == 0);

    tree.delete_neighbors();   // a second call does nothing
    REQUIRE(count_neighbours(tree) == 0);

    tree.generate_neighbors();
    REQUIRE(count_neighbours(tree) == built);
    REQUIRE(neighbours_point_into(tree));
}
