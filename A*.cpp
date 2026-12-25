
#include "AStar.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <set>
#include <tuple>
#include <unordered_map>
#include <vector>

using namespace std;

namespace {

constexpr double R = 6371000.0;
constexpr int MAX_TRANSFERS = 2;
constexpr int NO_ROUTE = -1;

const double INF =
    numeric_limits<double>::infinity();

// Expanded state: vertex, route, transfers
struct State {
    int vertex;
    int route;
    int transfers;
};

struct Label {
    double dist = INF;
    int hops = numeric_limits<int>::max();
    int parentState = -1;
    ServiceInfo incomingService;
    bool settled = false;
};

struct QueueNode {
    double f;
    double g;
    int hops;
    int transfers;
    int stateId;
};

struct CompareNode {
    bool operator()(
        const QueueNode& a,
        const QueueNode& b
    ) const {
        return tie(
            a.f, a.hops, a.transfers,
            a.g, a.stateId
        ) > tie(
            b.f, b.hops, b.transfers,
            b.g, b.stateId
        );
    }
};

// Convert a state into a unique integer index.
int encodeState(
    const State& s,
    int routeCount
) {
    return (
        s.vertex * (routeCount + 1)
        + s.route + 1
    ) * (MAX_TRANSFERS + 1) + s.transfers;
}

// Recover the state from an index.
State decodeState(
    int id,
    int routeCount
) {
    State s;

    s.transfers = id % (MAX_TRANSFERS + 1);
    id /= MAX_TRANSFERS + 1;

    s.route = id % (routeCount + 1) - 1;
    s.vertex = id / (routeCount + 1);

    return s;
}

bool validCoordinate(const Stop& s) {
    return isfinite(s.latitude) &&
           isfinite(s.longitude) &&
           s.latitude >= -90.0 &&
           s.latitude <= 90.0 &&
           s.longitude >= -180.0 &&
           s.longitude <= 180.0;
}

} // namespace

// Heuristic: spherical Haversine distance.
double haversineMeters(
    const Stop& u,
    const Stop& v
) {
    const double RAD = acos(-1.0) / 180.0;

    double lat1 = u.latitude * RAD;
    double lat2 = v.latitude * RAD;

    double dLat =
        (v.latitude - u.latitude) * RAD;

    double dLon =
        (v.longitude - u.longitude) * RAD;

    double a =
        pow(sin(dLat / 2.0), 2) +
        cos(lat1) * cos(lat2) *
        pow(sin(dLon / 2.0), 2);

    a = clamp(a, 0.0, 1.0);

    return 2.0 * R * asin(sqrt(a));
}

PATH_RESULT findShortestPathAStar(
    const Graph& graph,
    const string& strStartId,
    const string& strTargetId
) {
    PATH_RESULT result;

    const auto& stops = graph.getStops();
    const int n = static_cast<int>(stops.size());

    result.Parent.assign(n, -1);

    // Step 1: Validate input
    int start = graph.getStopIndex(strStartId);
    int target = graph.getStopIndex(strTargetId);

    if (start < 0 || target < 0 ||
        start >= n || target >= n) {
        result.Message = "Ma tram khong ton tai";
        return result;
    }

    if (start == target) {
        result.Found = true;
        result.TotalDistance = 0.0;
        result.Path = {start};
        result.Message = "Tram dau trung tram dich";
        return result;
    }

    for (const Stop& s : stops) {
        if (!validCoordinate(s)) {
            result.Message = "Toa do khong hop le";
            return result;
        }
    }

    // Step 2: Collect bus routes.
    set<string> routeSet;

    // Scaling ensures an admissible heuristic even
    // if edge weights have minor rounding differences.
    double alpha = 1.0;

    for (const DirectedEdge& de : graph.getEdges()) {
        const Edge& e = de.edge;

        if (e.type != EdgeType::BUS)
            continue;

        if (de.from < 0 || de.from >= n ||
            e.to < 0 || e.to >= n ||
            !isfinite(e.weight) ||
            e.weight < 0.0 ||
            e.services.empty()) {
            result.Message = "Du lieu canh khong hop le";
            return result;
        }

        double geo = haversineMeters(
            stops[de.from], stops[e.to]
        );

        if (geo > 0.0)
            alpha = min(alpha, e.weight / geo);

        for (const auto& service : e.services) {
            if (service.routeId.empty()) {
                result.Message = "Ma tuyen rong";
                return result;
            }

            routeSet.insert(service.routeId);
        }
    }

    if (routeSet.empty()) {
        result.Message = "Khong co canh xe buyt";
        return result;
    }

    // Step 3: Map route IDs to integer indices
    unordered_map<string, int> routeIndex;

    int routeCount = 0;

    for (const string& r : routeSet) {
        routeIndex[r] = routeCount++;
    }

    int stateCount =
        n * (routeCount + 1) *
        (MAX_TRANSFERS + 1);

    vector<Label> labels(stateCount);

    // Step 4: Build Haversine heuristic
    vector<double> h(n, 0.0);

    for (int v = 0; v < n; ++v) {
        h[v] = alpha * haversineMeters(
            stops[v], stops[target]
        );
    }

    // Step 5: Initialize the first state
    int firstState = encodeState(
        {start, NO_ROUTE, 0},
        routeCount
    );

    labels[firstState].dist = 0.0;
    labels[firstState].hops = 0;

    priority_queue<
        QueueNode,
        vector<QueueNode>,
        CompareNode
    > pq;

    pq.push({
        h[start],
        0.0,
        0,
        0,
        firstState
    });

    int bestGoal = -1;
    double bestDistance = INF;
    int bestTransfers =
        numeric_limits<int>::max();
    int bestHops =
        numeric_limits<int>::max();

    // Step 6: A* search
    while (!pq.empty()) {
        QueueNode cur = pq.top();
        pq.pop();

        // No remaining state can improve distance.
        if (cur.f > bestDistance)
            break;

        Label& current = labels[cur.stateId];

        // Skip stale or settled states.
        if (current.settled ||
            cur.g != current.dist ||
            cur.hops != current.hops) {
            continue;
        }

        current.settled = true;
        ++result.ExpandedStates;

        State s = decodeState(
            cur.stateId, routeCount
        );

        // Check goal using lexicographic criteria
        if (s.vertex == target) {
            if (
                bestGoal == -1 ||
                tie(cur.g, s.transfers, cur.hops) <
                tie(bestDistance, bestTransfers, bestHops)
            ) {
                bestGoal = cur.stateId;
                bestDistance = cur.g;
                bestTransfers = s.transfers;
                bestHops = cur.hops;
            }

            // Continue checking equal-distance paths.
            continue;
        }

        // Step 7: Relax all outgoing BUS edges
        for (const Edge& e :
             graph.getAdjacent(s.vertex)) {

            if (e.type != EdgeType::BUS)
                continue;

            for (const auto& service : e.services) {
                auto routeIt =
                    routeIndex.find(service.routeId);

                if (routeIt == routeIndex.end()) {
                    result.Message =
                        "Du lieu tuyen khong dong bo";
                    return result;
                }

                int nextRoute = routeIt->second;
                int nextTransfers = s.transfers;

                // Boarding the first bus is not a transfer.
                if (s.route != NO_ROUTE &&
                    s.route != nextRoute) {
                    ++nextTransfers;
                }

                // Maximum two transfers.
                if (nextTransfers > MAX_TRANSFERS)
                    continue;

                int nextState = encodeState(
                    {e.to, nextRoute, nextTransfers},
                    routeCount
                );

                double nextDist =
                    cur.g + e.weight;

                int nextHops = cur.hops + 1;

                Label& next = labels[nextState];

                bool improved =
                    nextDist < next.dist ||
                    (nextDist == next.dist &&
                     nextHops < next.hops);

                if (!improved || next.settled)
                    continue;

                // Step 8: Update state
                next.dist = nextDist;
                next.hops = nextHops;
                next.parentState = cur.stateId;
                next.incomingService = service;

                pq.push({
                    nextDist + h[e.to],
                    nextDist,
                    nextHops,
                    nextTransfers,
                    nextState
                });
            }
        }
    }

    // Step 9: No valid path
    if (bestGoal == -1) {
        result.Message =
            "Khong ton tai hanh trinh hop le";
        return result;
    }

    // Step 10: Reconstruct the selected journey
    vector<int> reversedPath;
    vector<ServiceInfo> reversedServices;

    int currentState = bestGoal;

    while (currentState != -1) {
        State s = decodeState(
            currentState, routeCount
        );

        reversedPath.push_back(s.vertex);

        if (currentState != firstState) {
            reversedServices.push_back(
                labels[currentState].incomingService
            );
        }

        currentState =
            labels[currentState].parentState;
    }

    result.Path.assign(
        reversedPath.rbegin(),
        reversedPath.rend()
    );

    result.SelectedServices.assign(
        reversedServices.rbegin(),
        reversedServices.rend()
    );

    // Reconstruct the parent list for the final path.
    for (size_t i = 1; i < result.Path.size(); ++i) {
        result.Parent[result.Path[i]] =
            result.Path[i - 1];
    }

    result.Found = true;
    result.TotalDistance = bestDistance;
    result.TransferCount = bestTransfers;
    result.EdgeCount = bestHops;
    result.Message = "Tim thay hanh trinh hop le";

    return result;
}
