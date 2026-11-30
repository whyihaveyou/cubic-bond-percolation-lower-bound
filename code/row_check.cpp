// Exact integer row check for the transfer matrix of selected geodesics on Z^3.
// Builds all states of memory m (direction words reduced modulo the signed axis
// permutations, trimmed as in Section 4 of the paper), reads upward-rounded integer
// weights from standard input (produced by certify.py), and verifies M h <= alpha h.
// The option --split records detour charges in half-units.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Integer = std::uint64_t;
using Wide = unsigned __int128;
using Point = std::array<int, 3>;
using Row = std::array<std::uint32_t, 6>;
constexpr auto absent = std::numeric_limits<std::uint32_t>::max();
constexpr Integer weight_unit = Integer{1} << 32;
constexpr Integer vector_unit = Integer{1} << 30;
constexpr int supported_memory = 15;
constexpr int label_count = 252;
constexpr int maximum_chords = 5;
static_assert(6 * (vector_unit + 1) < UINT64_MAX / (weight_unit / 2));
constexpr Integer known_counts[] = {1,6,30,150,726,3534,16926,81390,387966,1853886,
    8809878,41934150,198842742,943974510,4468911678,21175146054,100121875974};

Point advance(Point p, int step) {
    p[step/2] += step % 2 ? -1 : 1;
    return p;
}

int distance(const Point& x, const Point& y) {
    return std::abs(x[0]-y[0]) + std::abs(x[1]-y[1]) + std::abs(x[2]-y[2]);
}

int direction(const Point& x, const Point& neighbour) {
    for (int a = 0; a < 3; ++a) {
        if (neighbour[a] != x[a])
            return 2*a + (neighbour[a] < x[a]);
    }
    throw std::logic_error("expected a different neighbouring vertex");
}

Integer canonical(const int* steps, int begin, int end) {
    int axis_map[3] = {-1, -1, -1}, first_sign[3]{}, used = 0;
    Integer word = 1;
    for (int i = begin; i < end; ++i) {
        int axis = steps[i]/2, sign = steps[i]%2;
        if (axis_map[axis] < 0) {
            axis_map[axis] = used++;
            first_sign[axis] = sign;
        }
        word = (word << 3) | (2*axis_map[axis] + (first_sign[axis]^sign));
    }
    return word;
}

bool is_turn(const int* steps, int index) {
    return steps[index]/2 != steps[index+1]/2;
}

struct Graph {
    std::vector<Row> rows;
    Integer transitions = 0;
    std::array<Integer, label_count> labels{};
};

int split_offset(int k) {
    return 8*k*(k-1)+2*k;
}

std::array<int,3> decode(int label, bool split) {
    if (!split) return {label%6,(label/6)%2,label/12};
    int k = 0;
    while (k < maximum_chords && label >= split_offset(k+1)) ++k;
    int local = label-split_offset(k);
    return {k,local%2,local/2};
}

Graph make_graph(int memory, bool split) {
    const int horizon = 2*((memory+2)/2);
    Graph g;
    std::vector<Integer> words{1};
    std::unordered_map<Integer, std::uint32_t> ids{{1, 0}};
    for (std::size_t state = 0; state < words.size(); ++state) {
        int steps[supported_memory+1], n = 0;
        for (Integer w = words[state]; w > 1; w >>= 3)
            steps[n++] = static_cast<int>(w & 7);
        std::reverse(steps, steps+n);
        Point vertices[supported_memory+2]{};
        for (int i = 0; i < n; ++i) vertices[i+1] = advance(vertices[i], steps[i]);
        Row row;
        row.fill(absent);
        for (int d = 0; d < 6; ++d) {
            vertices[n+1] = advance(vertices[n], d);
            if (std::find(vertices, vertices+n+1, vertices[n+1]) != vertices+n+1)
                continue;
            steps[n] = d;
            int k = 0, marks = 0, future = 0;
            const int turn = n > 0 && is_turn(steps, n-1);
            for (int i = 0; i < n; ++i) {
                if (distance(vertices[i], vertices[n+1]) != 1) continue;
                if (n+1-i < 3) throw std::logic_error("invalid short chord");
                ++k;
                const int e = direction(vertices[i], vertices[n+1]);
                const int span = n+1-i;
                // With split marks each contribution is recorded in half-units.
                // The other detour edge has span span-2 or span+2, respectively.
                const int shorter = split && span-2 == 1 ? 2 : 1;
                const int longer = split && span+2 > memory+1 ? 2 : 1;
                // Turns starting or ending at the earlier endpoint i.
                marks += shorter*(is_turn(steps, i) && steps[i+1] == e);
                marks += longer*(i < 2 || (is_turn(steps, i-2) && (steps[i-2]^1) == e));
                // Turn ending at the new endpoint n+1.
                marks += shorter*(turn && steps[n-1] == e);
                future = std::max(future,longer);
            }
            // At most one turn can start at the new endpoint in the future.
            marks += future;
            if (k > maximum_chords || marks > (split ? 8 : 4)*k)
                throw std::logic_error("bad label");
            const int label = split ? split_offset(k)+2*marks+turn : k+6*(turn+2*marks);
            if (label >= label_count) throw std::logic_error("label overflow");
            if (decode(label,split) != std::array<int,3>{k,turn,marks})
                throw std::logic_error("label codec disagrees");
            int first = std::max(0, n+1-memory);
            while (first < n && n+1-first+distance(vertices[first],vertices[n+1]) > horizon)
                ++first;
            Integer key = canonical(steps, first, n+1);
            auto entry = ids.emplace(key, static_cast<std::uint32_t>(words.size()));
            if (entry.second) words.push_back(key);
            if (entry.first->second >= (1u << 24)-1)
                throw std::overflow_error("state index too large to pack");
            row[d] = (entry.first->second << 8) | static_cast<std::uint32_t>(label);
            ++g.labels[label];
            ++g.transitions;
        }
        g.rows.push_back(row);
    }
    return g;
}

void check_walk_counts(const Graph& graph, int memory) {
    std::vector<Integer> count(graph.rows.size(), 1), next(count.size());
    for (int n = 1; n <= memory+1; ++n) {
        for (std::size_t i = 0; i < count.size(); ++i) {
            Integer sum = 0;
            for (auto edge : graph.rows[i])
                if (edge != absent) sum += count[edge >> 8];
            next[i] = sum;
        }
        count.swap(next);
        if (count[0] != known_counts[n]) throw std::runtime_error("walk count mismatch");
    }
    std::cout << "count_n=" << memory+1 << " count_value=" << count[0] << '\n';
}

using Weights = std::array<Integer, label_count>;

void image(const Graph& g, const Weights& weights, const std::vector<Integer>& h,
           std::vector<Integer>& out) {
    for (std::size_t i = 0; i < h.size(); ++i) {
        Integer sum = 0;
        for (auto edge : g.rows[i])
            if (edge != absent) sum += h[edge >> 8] * weights[edge & 255];
        out[i] = sum;
    }
}

void check_weights(const Graph& g, const std::string& title, const Weights& weights) {
    for (int i = 0; i < label_count; ++i) {
        if (g.labels[i] && (!weights[i] || weights[i] > weight_unit/2))
            throw std::runtime_error("weights exceed verified product bounds");
    }
    std::vector<Integer> h(g.rows.size(), vector_unit), out(h.size());
    for (int iteration = 0; iteration < 72; ++iteration) {
        image(g, weights, h, out);
        Integer largest = *std::max_element(out.begin(), out.end());
        if (!largest) throw std::logic_error("zero row image");
        for (std::size_t i = 0; i < h.size(); ++i)
            h[i] = static_cast<Wide>(out[i])*vector_unit/largest+1;
    }
    image(g, weights, h, out);
    std::size_t worst = 0;
    Integer failures = 0;
    for (std::size_t i = 0; i < h.size(); ++i) {
        if (!h[i] || h[i] > vector_unit+1) throw std::logic_error("invalid vector");
        if (out[i] >= weight_unit*h[i]) ++failures;
        if (static_cast<Wide>(out[i])*h[worst] > static_cast<Wide>(out[worst])*h[i])
            worst = i;
    }
    std::cout << "row_test=" << title << " numerator=" << out[worst]
              << " denominator=" << weight_unit*h[worst] << " worst=" << worst
              << " failed_rows=" << failures << std::endl;
}

using Totals = std::array<int, 4>;
void short_histogram(const Graph& graph, std::size_t state, Totals totals,
                     std::map<Totals, Integer>& histogram, bool split) {
    ++histogram[totals];
    if (totals[0] == 8) return;
    for (auto edge : graph.rows[state]) {
        if (edge == absent) continue;
        auto [k,t,s] = decode(edge & 255,split);
        Totals dest = {totals[0]+1, totals[1]+k, totals[2]+t, totals[3]+s};
        short_histogram(graph, edge >> 8, dest, histogram, split);
    }
}

int main(int argc, char** argv) {
    if (argc < 2 || argc > 4)
        throw std::invalid_argument("expected suffix length [--split] [--histogram8]");
    int memory = std::stoi(argv[1]);
    if (memory < 3 || memory > supported_memory) throw std::invalid_argument("unsupported memory");
    bool split = false, short_test = false;
    for (int i = 2; i < argc; ++i) {
        std::string option = argv[i];
        if (option == "--split") split = true;
        else if (option == "--histogram8") short_test = true;
        else throw std::invalid_argument("unknown audit option");
    }
    auto g = make_graph(memory, split);
    std::cout << "memory=" << memory << " states=" << g.rows.size()
              << " transitions=" << g.transitions << std::endl;
    check_walk_counts(g, memory);
    if (short_test) {
        std::map<Totals, Integer> histogram;
        short_histogram(g, 0, {0,0,0,0}, histogram, split);
        for (const auto& [key, count] : histogram)
            std::cout << "hist " << key[0] << ' ' << key[1] << ' ' << key[2]
                      << ' ' << key[3] << ' ' << count << '\n';
        return 0;
    }
    std::string title;
    while (std::cin >> title) {
        Weights weights{};
        for (Integer& w : weights) {
            if (!(std::cin >> w)) throw std::invalid_argument("incomplete weight table");
        }
        check_weights(g, title, weights);
    }
}

