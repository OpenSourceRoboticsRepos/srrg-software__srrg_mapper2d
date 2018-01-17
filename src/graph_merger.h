#pragma once

#include "cloud2d.h"
#include "cloud2d_trajectory.h"
#include "cloud2d_trajectory_merger.h"
#include "aligner2d.h"
#include "simple_graph.h"

namespace srrg_mapper2d {

  class GraphMerger{
  public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW;
    GraphMerger(SimpleGraph* sgraph);

    void mergeVertices(OptimizableGraph::VertexSet vertices);
    void addVertexToMerge(VertexSE2* currentv);
    void addVerticesToMerge(OptimizableGraph::VertexSet& vertices);
    void triggerMerge();

    inline std::vector<OptimizableGraph::VertexSet> verticesToMerge() {return _vsetToMerge;}

    void connectNeighbors(OptimizableGraph::Vertex* reference_vertex, std::set<OptimizableGraph::Vertex*> neighbors);

    bool checkFreeVertices(OptimizableGraph::VertexSet vertices);
    void removeVertexFromVset(OptimizableGraph::Vertex* v);
    void removeVerticesFromVset(OptimizableGraph::VertexSet vertices);

    inline void setVertexMergingDistance(float vertex_merging_distance){_vertex_merging_distance = vertex_merging_distance;}
    inline void setMergingDistance(float merging_distance){_c2DMerger->setMergingDistance(merging_distance);}
    inline void setProjectiveMerge(bool projective_merge){_c2DMerger->setProjectiveMerge(projective_merge);}
    inline void setVoxelizeResolution(float voxelizeResolution){_c2DMerger->setVoxelizeResolution(voxelizeResolution);}

    inline void setGraphMap(SimpleGraph* sgraph){_sgraph = sgraph;}


  protected:
    float _vertex_merging_distance;

    std::vector<OptimizableGraph::VertexSet> _vsetToMerge;
    std::vector<bool> _ableToMerge;

    SimpleGraph* _sgraph;
    Projector2D* _projector;
    Cloud2DAligner* _c2DAligner;
    Cloud2DWithTrajectoryMerger* _c2DMerger;

    //Aligner parameters
    float _inliers_distance;
    float _min_inliers_ratio;
    int _min_num_correspondences;
  };

}
