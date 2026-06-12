#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
#include <chrono>
#include <cstdint>
#include <stack>
#include <vector>
#include <span>

#define WINDOWS_MEMORY_USAGE
#ifdef WINDOWS_MEMORY_USAGE
#include <windows.h>
#include <psapi.h>
#pragma comment(lib, "psapi.lib")
#endif

// #define GREY
#define UNORDERED_MAP

#ifdef UNORDERED_MAP
#include <unordered_map>
#else
#include <map>
#endif

// #define DEBUG
// #define CUSTOM_GRAPH
#define SOURCE_ID_COUNT 5

#ifdef DEBUG
#define DEBUG_PRINT(...) printf(__VA_ARGS__)
#else // DEBUG
#define DEBUG_PRINT(...) ((void)0)
#endif
#ifdef _MSC_VER
#define POPCOUNT(a) __popcnt16(a)
#else
#define POPCOUNT(a) __builtin_popcount(a)
#endif
#define NULL_MASK 0

struct GenConfig {
  uint32_t from_id;
  uint32_t to_id;
  uint32_t nodes;
  uint32_t edges;
  uint64_t amount;
  uint32_t layers;
  double gaussian_epsilon;
  uint32_t noise_nodes;
  uint32_t noise_edges;
  uint32_t seed;
};

struct Node;
struct Edge {
  Node *from;
  Node *to;
  uint64_t amount = 0;
};
struct Node {
  uint32_t id;
  uint64_t amount = 0;
  uint32_t order;
  std::vector<Edge *> edges;
  std::vector<Edge *> in_edges;
};

#include <numeric>

std::vector<uint32_t> gaussian_dist(uint32_t n, uint32_t l, float eps,
                                    std::mt19937 &rng) {
  if (l == 0 || n < l)
    return {};
  std::vector<uint32_t> res(l, 1);

  if (l <= 2) {
    if (l == 2)
      res[1] = n - 1;
    else
      res[0] = n;
    return res;
  }

  uint32_t target = n - l;
  std::vector<float> w(l);
  float c = (l - 1) / 2.0f, s = eps > 0 ? eps : 1.0f, sum_w = 0;

  for (size_t i = 1; i < l - 1; i++) {
    float x = (i - c) / s;
    w[i] = std::exp(-0.5f * x * x);
    sum_w += w[i];
  }

  uint32_t cur = 0;
  for (size_t i = 1; i < l - 1; i++) {
    uint32_t add = static_cast<uint32_t>(w[i] / sum_w * target);
    res[i] += add;
    cur += add;
  }

  if (cur < target) {
    std::uniform_int_distribution<size_t> d(1, l - 2);
    while (cur < target)
      res[d(rng)]++, cur++;
  }
  return res;
}

std::vector<Node> generate_graph(GenConfig conf) {
  uint32_t N = conf.nodes + conf.noise_nodes, s_id = conf.from_id,
           e_id = conf.to_id;
  uint32_t L = conf.layers;
  std::mt19937 rng(conf.seed);

  std::vector<uint32_t> ids;
  ids.reserve(N - 2);
  for (uint32_t i = 0; i < N; i++)
    if (i != s_id && i != e_id)
      ids.push_back(i);
  std::shuffle(ids.begin(), ids.end(), rng);

  std::vector<uint32_t> gaussian =
      gaussian_dist(conf.nodes, L, conf.gaussian_epsilon, rng);

  auto add_edge = [&](Node &src, Node &dst) {
    if (src.order >= dst.order)
      return false;
    // DUBLICATE
    for (auto &e : src.edges)
      if (e->to == &dst)
        return false;

    src.edges.push_back(new Edge{&src, &dst, 0});
    dst.in_edges.push_back(src.edges.back());
    return true;
  };

  std::vector<Node> nodes;
  nodes.resize(N);

  nodes[0] = {s_id, 0, 0, {}, {}};

  uint32_t edges_proc = 0, n_proc = 1;

  uint32_t last_layer_offest = 0;
  for (uint32_t l = 1; l < L - 1; l++) {
    uint32_t cnt = gaussian[l];
    for (uint32_t i = 0; i < cnt; i++) {
      nodes[n_proc] = {ids[n_proc - 1], 0, n_proc, {}, {}};
      n_proc++;
    }
    std::span<Node> cur = std::span(nodes).subspan(
        last_layer_offest + gaussian[l - 1], gaussian[l]);

    std::span<Node> prev =
        std::span(nodes).subspan(last_layer_offest, gaussian[l - 1]);
    uint32_t n1 = prev.size(), n2 = cur.size();

    if (n1 >= n2) {
      for (uint32_t i = 0; i < n1; i++) {
        add_edge(prev[i], cur[i % n2]);
      }
    } else {
      for (uint32_t j = 0; j < n2; j++) {
        add_edge(prev[j % n1], cur[j]);
      }
    }
    edges_proc += (std::max)(n1, n2);
    last_layer_offest += gaussian[l - 1];
  }

  nodes[n_proc] = {e_id, 0, n_proc, {}, {}};
  Node &end_node = nodes[n_proc];
  n_proc++;
  for (auto &n : std::span(nodes).subspan(last_layer_offest, gaussian[L - 2])) {
    add_edge(n, end_node);
  }
  last_layer_offest += gaussian[L - 2];
  edges_proc += gaussian[L - 2];

  uint32_t remaining = conf.edges - edges_proc;
  std::uniform_int_distribution<uint32_t> dist(0, UINT32_MAX);

  while (remaining > 0) {
    uint32_t gen_num_1 = dist(rng) % (n_proc - 1);
    uint32_t gen_num_2 = gen_num_1 + 1 + dist(rng) % (n_proc - gen_num_1 - 1);

    auto &src = nodes[gen_num_1];
    auto &dst = nodes[gen_num_2];

    if (add_edge(src, dst)) {
      edges_proc++;
      remaining--;
    }
  }

  nodes[n_proc - 1].amount = conf.amount;

  for (int i = n_proc - 1; i > 0; i--) {
    Node &dst = nodes[i];

    uint32_t m = dst.in_edges.size();

    uint64_t base = dst.amount / m;
    if (base <= 0) {
      printf("BASE = 0\n");
      printf("Test is corrupted\n");
    }
    uint64_t rem = dst.amount % m;

    uint32_t k = 0;
    for (auto *e : dst.in_edges) {
      uint64_t val = base + (k++ < rem ? 1 : 0);

      e->amount = val;
      e->from->amount += val;
    }
  }

  // NOISE
  std::uniform_int_distribution<uint64_t> amount_dist(1, conf.amount);
  for (; n_proc < N; n_proc++) {
    nodes[n_proc] = {ids[n_proc - 2], amount_dist(rng), dist(rng) % N, {}, {}};
  }

  uint32_t noise_edges_remain = conf.noise_edges;
  while (noise_edges_remain > 0) {
    Node &src = nodes[dist(rng) % N];
    Node &dst = nodes[dist(rng) % N];

    if (add_edge(src, dst))
      noise_edges_remain--;
    else if (add_edge(dst, src))
      noise_edges_remain--;
  }

  std::vector<Edge *> all_edges;
  for (auto &node : nodes)
    for (auto &e : node.edges)
      all_edges.push_back(e);

  std::sort(all_edges.begin(), all_edges.end(),
            [](Edge *a, Edge *b) { return a->from->order < b->from->order; });

  return nodes;
}

using id = uint32_t;
using amount = uint64_t;
using mask_t = uint16_t;

#ifdef UNORDERED_MAP
std::vector<std::unique_ptr<std::unordered_map<amount, std::vector<mask_t>>>>
    precomp_cache;
#else
std::vector<std::unique_ptr<std::map<amount, std::vector<mask_t>>>>
    precomp_cache;
#endif

struct QEntry {
  id node_id;
  amount t_amount;
  mask_t mask;
  int minus_m;
};

struct EdgeData {
  uint32_t from_id;
  amount val;
};

struct CSRGraph {
  uint32_t N;
  std::vector<uint64_t> offsets_in;
  std::vector<EdgeData> edges_data;
  std::vector<uint32_t> out_degree;

  std::vector<amount> t_amount;
  std::vector<int> minus_m;

  struct EdgeView {
    const EdgeData *data;
    uint64_t count;
  };

  EdgeView in_edges(uint32_t node_id) const {
    return {edges_data.data() + offsets_in[node_id],
            offsets_in[node_id + 1] - offsets_in[node_id]};
  }
};

CSRGraph to_csr(const std::vector<Node> &nodes) {
  CSRGraph csr;
  csr.N = nodes.size();
  csr.offsets_in.assign(csr.N + 1, 0);
  csr.out_degree.assign(csr.N, 0);

  for (const auto &n : nodes) {
    uint32_t id = n.id;
    csr.offsets_in[id + 1] += n.in_edges.size();
    for (const Edge *e : n.edges)
      if (e->from)
        csr.out_degree[id]++;
  }
  std::partial_sum(csr.offsets_in.begin(), csr.offsets_in.end(),
                   csr.offsets_in.begin());

  uint64_t total = csr.offsets_in[csr.N];
  csr.edges_data.resize(total);
  csr.t_amount.assign(csr.N, 0);
  csr.minus_m.assign(csr.N, 0);

  auto pos = csr.offsets_in;
  for (const auto &n : nodes) {
    uint32_t id = n.id;
    for (const Edge *e : n.in_edges) {
      if (!e || !e->from)
        continue;
      uint64_t idx = pos[id]++;
      csr.edges_data[idx] = {e->from->id, e->amount};
    }
  }
  return csr;
}

void precompute_node(uint32_t node_idx, const EdgeData *edges, uint32_t count) {
  if (count == 0 || count > 16) {
    return;
  }
  if (precomp_cache[node_idx]) {
    return;
  }

  #ifdef UNORDERED_MAP
    auto &cmap = precomp_cache[node_idx] =
      std::make_unique<std::unordered_map<amount, std::vector<mask_t>>>();
  #else
      auto &cmap = precomp_cache[node_idx] =
      std::make_unique<std::map<amount, std::vector<mask_t>>>();
  #endif

#ifndef GREY
  for (mask_t m = 0; m < (1u << count); m++) {
    amount s = 0;

    for (uint32_t j = 0; j < count; j++)
      if ((m >> j) & 1)
        s += edges[j].val;
    (*cmap)[s].push_back(m);
  }
#else
  amount s = 0;
    mask_t prev_gray = 0;

    for (mask_t m = 0; m < (1u << count); ++m) {
        mask_t gray = m ^ (m >> 1);
        mask_t diff = gray ^ prev_gray;

        if (m != 0) {
            int bit = POPCOUNT(diff);
            if (gray & (1u << bit))
                s += edges[bit].val;
            else
                s -= edges[bit].val;
        }

        (*cmap)[s].push_back(gray);
        prev_gray = gray;
    }
#endif
}

struct BranchPoint {
  id node_id;
  amount br_amount;
  mask_t mask;
  int q_bottom;
  int q_top;
  int saved_M;
};

#ifdef DEBUG
std::vector<id> alg(CSRGraph &g, id e_id, amount t_amount, std::vector<uint32_t> new_to_old) {
#else
std::vector<id> alg(CSRGraph &g, id e_id, amount t_amount) {
#endif

  for (uint32_t i = 0; i < g.N; i++) {
    precompute_node(i, g.in_edges(i).data, g.in_edges(i).count);
  }

  std::vector<id> nodes_that_can_be_reached;

  DEBUG_PRINT("[DEBUG] Starting alg for node %u with amount %llu\n", new_to_old[e_id],
              t_amount);

  std::stack<BranchPoint> brunches;
  auto push_brunches = [&](const std::vector<mask_t> &masks, int cnt,
                           id node_id, amount amt, int qb, int qt, int cur_m) {
    DEBUG_PRINT("[DEBUG] Branching: node %u, amount %llu, masks count: %zu\n",
                new_to_old[node_id], amt, masks.size());
    for (int i = 0; i < cnt; i++) {
      auto m = masks[i];
      DEBUG_PRINT("[DEBUG]  - Push mask: 0x%x\n", m);
      brunches.push({node_id, amt, m, qb, qt, cur_m});
    }
  };

  std::vector<QEntry> q(g.N);

  int M = 0, last_q_bottom = 0;
  int c_q_bottom = 0, c_q_top = 0;

  auto add_to_q = [&](id cur_id, int &qt, uint64_t amount, int minus_m) {
    DEBUG_PRINT("[DEBUG]  -> pushing node %u to Q at %d\n", new_to_old[cur_id], qt);
    q[qt++] = {cur_id, amount, NULL_MASK, minus_m};
  };

  auto process_edges_and_push_to_q = [&](id cur_id, mask_t m, int &qt) {
    DEBUG_PRINT("[DEBUG] processing edges of: node %u, mask 0x%x\n", new_to_old[cur_id],
                m);

    auto view = g.in_edges(cur_id);
    for (size_t i = 0; i < view.count; i++) {
      id prev = view.data[i].from_id;
      if ((m >> i) & 1) {
        g.t_amount[prev] += view.data[i].val;
        g.minus_m[prev]++;
        DEBUG_PRINT("[DEBUG]  -> prev node %u: new t_amount=%llu, minus_m=%d\n",
                    new_to_old[prev], g.t_amount[prev], g.minus_m[prev]);
      }
      g.out_degree[prev]--;
      if (g.out_degree[prev] == 0) {
        DEBUG_PRINT("[DEBUG]  -> node %u reached 0 out_edges\n", new_to_old[prev]);
        add_to_q(prev, qt, g.t_amount[prev], g.minus_m[prev]);
      }
    }
  };
  add_to_q(e_id, c_q_top, t_amount, 0);

  while (c_q_bottom < c_q_top) {
    while (c_q_bottom < c_q_top) {
      QEntry &node = q[c_q_bottom++];
      DEBUG_PRINT("[DEBUG] Processing Q: node %u, t_amount %llu, M %d\n",
                  new_to_old[node.node_id], node.t_amount, M);
      if (g.minus_m[node.node_id] == M) {
        DEBUG_PRINT("[DEBUG] Node %u can be reached\n", new_to_old[node.node_id]);
        nodes_that_can_be_reached.push_back(node.node_id);
        //printf("Node found: %d\n", id_translator[node.node_id]);
#ifdef SOURCE_ID_COUNT
        if (nodes_that_can_be_reached.size() > SOURCE_ID_COUNT)
          return nodes_that_can_be_reached;
#endif
      }

      auto &node_cache_ptr = precomp_cache[node.node_id];
      if (!node_cache_ptr && g.in_edges(node.node_id).count <= 16) {
        precompute_node(node.node_id, g.in_edges(node.node_id).data,
                        g.in_edges(node.node_id).count);
      }

      std::vector<mask_t> *m_list_ptr = nullptr;
      if (node_cache_ptr) {
        auto it = node_cache_ptr->find(node.t_amount);
        if (it != node_cache_ptr->end())
          m_list_ptr = &it->second;
      }
      // Fallback
      if (!m_list_ptr) {
        if (node.t_amount == 0) {
          static std::vector<mask_t> zero_mask = {0};
          m_list_ptr = &zero_mask;
        } else {
          DEBUG_PRINT("[DEBUG] Dead end at node %u\n", new_to_old[node.node_id]);
          break;
        }
      }
      auto &m_list = *m_list_ptr;

      if (m_list.empty() && node.t_amount != 0) {
        DEBUG_PRINT("[DEBUG] Dead end at node %u\n", new_to_old[node.node_id]);
        break;
      }
      if (m_list.size() > 1) {
        push_brunches(m_list, m_list.size() - 1, node.node_id, node.t_amount,
                      c_q_bottom - 1, c_q_top, M);
      }

      auto mask = m_list[m_list.size() - 1];
      int ones = POPCOUNT(mask);
      M += ones - node.minus_m;
      DEBUG_PRINT("[DEBUG] M updated: %d (ones: %d, minus_m: %d)\n", M, ones,
                  node.minus_m);
      node.mask = mask;
      process_edges_and_push_to_q(node.node_id, mask, c_q_top);
    }
    last_q_bottom = c_q_bottom;

    if (brunches.empty()) {
      DEBUG_PRINT("[DEBUG] Brunches is empty\n");
      break;
    }

    auto br = brunches.top();
    brunches.pop();
    DEBUG_PRINT(
        "[DEBUG] Popped brunch: node %u, mask 0x%x, q_range [%d, %d]\n",
        new_to_old[br.node_id], br.mask, br.q_bottom, br.q_top);

    for (int i = br.q_bottom; i < last_q_bottom; i++) {
      mask_t m = q[i].mask;
      DEBUG_PRINT("[DEBUG] Undo node %u (mask 0x%x)\n", new_to_old[q[i].node_id],
                  m);
      for (size_t j = 0; j < g.in_edges(q[i].node_id).count; j++) {
        id prev = g.in_edges(q[i].node_id).data[j].from_id;
        amount undo_amount = g.in_edges(q[i].node_id).data[j].val;
        if ((m >> j) & 1) {
          g.t_amount[prev] -= undo_amount;
          g.minus_m[prev]--;
        }
        g.out_degree[prev]++;
      }
    }
    int ones = POPCOUNT(br.mask);
    M = br.saved_M + ones - g.minus_m[br.node_id];
    DEBUG_PRINT("[DEBUG] M updated: %d (ones: %d, saved_M: %d, minus_M: %d)\n",
                M, ones, br.saved_M, q[br.node_id].minus_m);

    c_q_bottom = br.q_bottom;
    c_q_top = br.q_top;

    DEBUG_PRINT(
        "[DEBUG] insert in q_bottom node from branch: node %u, mask 0x%x\n",
        new_to_old[br.node_id], br.mask);
    q[c_q_bottom++] = {br.node_id, g.t_amount[br.node_id], br.mask,
                       g.minus_m[br.node_id]};
    process_edges_and_push_to_q(br.node_id, br.mask, c_q_top);
    DEBUG_PRINT("[DEBUG] new branche q_top: %d, q_bottom %d\n", c_q_top,
                c_q_bottom);
  }

  return nodes_that_can_be_reached;
}

std::pair<CSRGraph, std::vector<uint32_t>>
build_reachable_subgraph(const CSRGraph &g, uint32_t end_id) {
  std::vector<bool> vis(g.N, false);
  std::vector<uint32_t> q = {end_id};
  vis[end_id] = true;
  for (size_t i = 0; i < q.size(); i++) {
    uint32_t u = q[i];
    auto view = g.in_edges(u);
    for (uint64_t k = 0; k < view.count; k++) {
      uint32_t v = view.data[k].from_id;
      if (!vis[v]) {
        vis[v] = true;
        q.push_back(v);
      }
      if (view.data->val <= 0) {
        printf("VAL = 0\n");
        printf("Test is corrupted\n");
      }
    }
  }

  std::vector<uint32_t> old_to_new(g.N, UINT32_MAX), new_to_old;
  new_to_old.reserve(q.size());
  for (uint32_t old_id : q) {
    old_to_new[old_id] = new_to_old.size();
    new_to_old.push_back(old_id);
  }

  CSRGraph res;
  res.N = new_to_old.size();
  res.offsets_in.assign(res.N + 1, 0);
  res.out_degree.assign(res.N, 0);

  for (uint32_t new_id = 0; new_id < res.N; new_id++) {
    uint32_t old_id = new_to_old[new_id];
    auto view = g.in_edges(old_id);
    res.offsets_in[new_id + 1] = view.count;
  }
  std::partial_sum(res.offsets_in.begin(), res.offsets_in.end(),
                   res.offsets_in.begin());

  uint64_t total = res.offsets_in[res.N];
  res.edges_data.resize(total);
  res.t_amount.assign(res.N, 0);
  res.minus_m.assign(res.N, 0);

  auto pos = res.offsets_in;
  for (uint32_t new_id = 0; new_id < res.N; new_id++) {
    uint32_t old_id = new_to_old[new_id];
    auto view = g.in_edges(old_id);
    for (uint64_t k = 0; k < view.count; k++) {
      uint32_t from_old = view.data[k].from_id;
      if (vis[from_old]) {
        uint64_t idx = pos[new_id]++;
        uint32_t from_new = old_to_new[from_old];
        res.edges_data[idx] = {from_new, view.data[k].val};
        res.out_degree[from_new]++;
      }
    }
  }

  return {res, new_to_old};
}

#ifdef WINDOWS_MEMORY_USAGE
size_t get_memory_mb() {
    PROCESS_MEMORY_COUNTERS pmc;
    GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc));
    return pmc.WorkingSetSize / (1024 * 1024); // MB
}
#endif

int main() {
#ifndef CUSTOM_GRAPH
  std::vector<uint32_t> seeds = {42, 966, 1};

  for (int i = 0; i < 3; i++) {
    GenConfig conf;
    conf.from_id = 1;
    conf.to_id = 500;
    conf.nodes = 1000;
    conf.edges = 1500;
    conf.layers = 11;
    conf.gaussian_epsilon = 1.5;
    conf.noise_nodes = 100000;
    conf.noise_edges = 100000;
    conf.amount = 18446744073709551615ULL;
    conf.seed = seeds[i];

    printf("Generating the graph:\n");
    auto nodes = generate_graph(conf);

    uint64_t max = 0;
    uint64_t edges_count = 0;
    for (auto i : nodes) {
      max = (std::max)(max, i.in_edges.size());
      edges_count += i.in_edges.size();
    }
    printf("max in edges: %lld, nodes: %lld, edges: %lld\n", max, nodes.size(),
           edges_count);
    if (max > 16) {
      printf("Graph is too dense\n");
      system("pause");
      continue;
    }

    CSRGraph full = to_csr(nodes);

    auto [g, new_to_old] = build_reachable_subgraph(full, conf.to_id);

    std::vector<uint32_t> old_to_new(full.N, UINT32_MAX);
    for (uint32_t new_id = 0; new_id < new_to_old.size(); new_id++)
      old_to_new[new_to_old[new_id]] = new_id;

    precomp_cache.resize(g.N);

    printf("Starting the algo:\n");

    uint32_t end_new_id = old_to_new[conf.to_id];
#ifdef WINDOWS_MEMORY_USAGE
    auto memory_before = get_memory_mb();
#endif
    auto start = std::chrono::steady_clock::now();
#ifdef DEBUG
    auto res = alg(g, end_new_id, conf.amount, new_to_old);
#else
    auto res = alg(g, end_new_id, conf.amount);
#endif
    auto end = std::chrono::steady_clock::now();
#ifdef WINDOWS_MEMORY_USAGE
    auto memory_after = get_memory_mb();
#endif

    printf("Nodes that can be reached: ");
    for (auto new_id : res) {
      id old_id = new_to_old[new_id];
      if (old_id != conf.to_id)
        printf("%d, ", old_id);
    }
    puts("");
    auto duration =
        std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    printf("Time elapsed for the algorithm: %lld ms\n", duration.count());
#ifdef WINDOWS_MEMORY_USAGE
    printf("Memory used for the algorithm: %lld Mb\n",
           memory_after - memory_before);
#endif
    precomp_cache.clear();
  }
#else
  uint32_t n, m, to_id;
  uint64_t amt;
  printf("N M: ");
  scanf("%u %u", &n, &m);
  std::vector<Node> nodes(n);
  for (uint32_t i = 0; i < n; ++i)
    nodes[i] = {i, 0, i, {}, {}};
  printf("Edges (from to amt):\n");
  for (uint32_t i = 0; i < m; ++i) {
    uint32_t u, v;
    uint64_t a;
    scanf("%u %u %llu", &u, &v, &a);
    Edge *edge = new Edge{&nodes[u], &nodes[v], a};
    nodes[u].edges.push_back(edge);
    nodes[v].in_edges.push_back(edge);
    nodes[u].amount += a;
  }
  printf("End Amount: ");
  scanf("%u %llu", &to_id, &amt);

  CSRGraph full = to_csr(nodes);
  auto [g, new_to_old] = build_reachable_subgraph(full, to_id);
  std::vector<uint32_t> old_to_new(full.N, UINT32_MAX);
  for (uint32_t new_id = 0; new_id < new_to_old.size(); new_id++)
    old_to_new[new_to_old[new_id]] = new_id;

  precomp_cache.resize(g.N);

  uint32_t end_new_id = old_to_new[to_id];
#ifdef WINDOWS_MEMORY_USAGE
  auto memory_before = get_memory_mb();
#endif
  auto start = std::chrono::steady_clock::now();
#ifdef DEBUG
    auto res = alg(g, end_new_id, amt, new_to_old);
#else
    auto res = alg(g, end_new_id, amt);
#endif
  auto end = std::chrono::steady_clock::now();
#ifdef WINDOWS_MEMORY_USAGE
  auto memory_after = get_memory_mb();
#endif

  printf("Nodes that can be reached: ");
  for (auto new_id : res) {
    id old_id = new_to_old[new_id];
    if (old_id != to_id)
      printf("%d, ", old_id);
  }
  puts("");
  auto duration =
      std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
  printf("Time elapsed for the algorithm: ");
  if (duration.count() < 1)
  printf("<1 ms\n");
  else
    printf("%lld ms\n", duration.count());
   
#ifdef WINDOWS_MEMORY_USAGE
  printf("Memory used for the algorithm: ");
  if (memory_after - memory_before < 1)
    printf("<1 Mb\n");
  else
    printf("%lld", memory_after - memory_before);
#endif
  precomp_cache.clear();

#endif

  system("pause");
  return 0;
}

/*
9 9
6 3 15
7 3 15
7 4 10
5 4 25
4 1 15
4 2 10
1 0 15
2 0 10
3 1 15
0 25
*/





