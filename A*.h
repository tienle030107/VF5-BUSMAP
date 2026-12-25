#pragma once
#include "Graph.hpp"
#include <string>
#include <vector>
struct PATH_RESULT {
    bool Found = false;
    double TotalDistance = 0.0;
    std::vector<int> Parent;
    std::vector<int> Path;
    std::string Message;

    std::vector<ServiceInfo> SelectedServices;
    int TransferCount = 0;
    int EdgeCount = 0;
    int ExpandedStates = 0;
};

double haversineMeters(
    const Stop& u,
    const Stop& v
);

PATH_RESULT findShortestPathAStar(
    const Graph& graph,
    const std::string& strStartId,
    const std::string& strTargetId
);
