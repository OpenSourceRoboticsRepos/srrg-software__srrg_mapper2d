#pragma once

#include "cloud2d.h"
#include "cloud2d_trajectory.h"
#include "merger2d.h"
#include "aligner2d.h"
#include "nn_correspondence_finder2d.h"
#include "cloud_processor.h"
#include "simple_graph.h"

namespace srrg_mapper2d {

  class GraphMerger{
  public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW;
    GraphMerger(SimpleGraph* sgraph);

    void mergeClouds(Cloud2DWithTrajectory* cloud_origin, Cloud2DWithTrajectory* cloud_current, Eigen::Isometry2f& transform, Cloud2DWithTrajectory* cloud_merged);
  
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
    inline void setMergingDistance(float merging_distance){_merging_distance = merging_distance;}
    inline void setVoxelizeResolution(float voxelize_resolution){_voxelize_resolution = voxelize_resolution;}
    inline void setProjectiveMerge(bool projective_merge){_projective_merge = projective_merge;}

    inline void setGraphMap(SimpleGraph* sgraph){_sgraph = sgraph;}


  protected:
    float _vertex_merging_distance;
    float _merging_distance;
    float _voxelize_resolution;
    bool _projective_merge;

    std::vector<OptimizableGraph::VertexSet> _vsetToMerge;
    std::vector<bool> _ableToMerge;

    SimpleGraph* _sgraph;
    Merger2D* _merger;
    Projector2D* _projector;
    Cloud2DAligner* _c2DAligner;

    float _inliersDistance;
    float _minInliersRatio;
    int _minNumCorrespondences;
  };

}
