#include "graph_merger.h"

namespace srrg_mapper2d {

  GraphMerger::GraphMerger(SimpleGraph* sgraph){
    _sgraph = sgraph;
    _vertex_merging_distance = 1;

    //create projector of 2*M_PI 
    float fov = 2*M_PI; 
    int num_ranges = 720;
    _projector = new Projector2D;
    _projector->setFov(fov);
    _projector->setNumRanges(num_ranges);

    //Init Cloud Merger
    _c2DMerger = new Cloud2DWithTrajectoryMerger;
    
    //Init Cloud Aligner
    _c2DAligner=new Cloud2DAligner(_projector);
    _c2DAligner->useNNCorrespondenceFinder();

    _inliers_distance = 0.05;
    _min_inliers_ratio = 0.8;
    _min_num_correspondences = 100;

    _c2DAligner->setInliersDistance(_inliers_distance);
    _c2DAligner->setMinInliersRatio(_min_inliers_ratio);
    _c2DAligner->setMinNumCorrespondences(_min_num_correspondences);
  }

  void GraphMerger::mergeVertices(OptimizableGraph::VertexSet vertices){
    std::cerr << "Merging vertices: ";
    for (OptimizableGraph::VertexSet::iterator itv = vertices.begin(); itv!= vertices.end(); itv++){
      OptimizableGraph::Vertex* v = (OptimizableGraph::Vertex*) *itv;
      std::cerr << v->id() << " ";
    }
    std::cerr << std::endl;
  
    //Vertex with lowest id is the reference in which we will merge the newest clouds (new overwrites old).
    //Vertex with the highest id will keep the merged cloud after the process.
    VertexSE2* reference_vertex = 0;
    VertexSE2* current_vertex = 0;
    for (OptimizableGraph::VertexSet::iterator itv = vertices.begin(); itv!= vertices.end(); itv++){
      VertexSE2* v = (VertexSE2*) *itv;
      if (!reference_vertex || reference_vertex->id() > v->id())
	reference_vertex = v;
      if (!current_vertex || current_vertex->id() < v->id())
	current_vertex = v;
    }
    std::cerr << "Reference Vertex " << reference_vertex->id() << std::endl;
    std::cerr << "Current Vertex " << current_vertex->id() << std::endl;
  
    //We store which vertices have been finally merged and which transform has been used in the merge.
    std::map<OptimizableGraph::Vertex*, Eigen::Isometry2f> vertices_transforms_merged; 
    for (OptimizableGraph::VertexSet::iterator itv = vertices.begin(); itv!= vertices.end(); itv++){
      VertexSE2* v = (VertexSE2*) *itv;
      if (v != reference_vertex){
	//Using directly the relative pose estimation for merging
	Eigen::Isometry2f relative_transf = reference_vertex->estimate().toIsometry().cast<float>().inverse() * v->estimate().toIsometry().cast<float>(); 

	//logging alignment
	char align_logfilename[1024];
	sprintf(align_logfilename, "align-%05d-%05d-%05d.dat", _sgraph->currentVertex()->id(), reference_vertex->id(), v->id());
	ofstream log_stream(align_logfilename);
	Eigen::Vector3f reltransf(t2v(relative_transf));
	log_stream << _sgraph->currentVertex()->id() << " " << reference_vertex->id() << " " << v->id() << " " << reltransf.transpose() << endl;

	Cloud2DWithTrajectory* cloud_merged = new Cloud2DWithTrajectory;
	Cloud2DWithTrajectory* cloud_origin = dynamic_cast<Cloud2DWithTrajectory*>(_sgraph->vertexCloud(reference_vertex));
	Cloud2DWithTrajectory* cloud_current = dynamic_cast<Cloud2DWithTrajectory*>(_sgraph->vertexCloud(v));
      
	//logging merge
	char filename1[100],filename2[100];
	sprintf(filename1, "cloud_merge_%d_%d.dat", _sgraph->currentVertex()->id(), reference_vertex->id());
	sprintf(filename2, "cloud_merge_%d_%d.dat", _sgraph->currentVertex()->id(), v->id());
	ofstream os1(filename1), os2(filename2);
	cloud_origin->save(os1);
	cloud_current->save(os2);

	std::cerr << "Merging with initial transf: " << t2v(relative_transf).transpose() << std::endl;
	_c2DMerger->setReference(cloud_origin);	  
	_c2DMerger->setCurrent(cloud_current);
	_c2DMerger->compute(relative_transf);
	cloud_merged = _c2DMerger->cloudMerged();
	relative_transf = _c2DMerger->transform();
	std::cerr << "Transf after merging: " << t2v(relative_transf).transpose() << std::endl;
	Cloud2DWithTrajectory* c = (Cloud2DWithTrajectory*) _sgraph->vertexCloud(reference_vertex);
	delete c;
      
	//logging merge
	char filenamem[100];
	sprintf(filenamem, "cloud_merge_%d_%d_%d.dat", _sgraph->currentVertex()->id(), reference_vertex->id(), v->id());
	ofstream osm(filenamem);
	cloud_merged->save(osm);



	Eigen::Vector3f colorM(0.6, 0, 0);
	cloud_merged->setColor(colorM);
	_sgraph->verticesClouds()[reference_vertex] = cloud_merged;
	vertices_transforms_merged.insert(std::make_pair(v,relative_transf));
      }
    }

    if (vertices_transforms_merged.size()){
      //we transform the cloud merged in the reference_vertex to the currentv
      Cloud2DWithTrajectory* c = (Cloud2DWithTrajectory*) _sgraph->vertexCloud(reference_vertex);

      Cloud2DWithTrajectory* cnew = new Cloud2DWithTrajectory;
      *cnew = *c;

      Eigen::Isometry2f movetransf = vertices_transforms_merged[current_vertex];
      //Eigen::Isometry2f movetransf = reference_vertex->estimate().toIsometry().inverse() *current_vertex->estimate().toIsometry();
      cnew->transformInPlace(movetransf.inverse());
      cnew->changeTrajectoryOrigin(current_vertex->estimate().toIsometry().cast<float>());	      
      cnew->setPose(current_vertex->estimate().toIsometry().cast<float>());
      _sgraph->verticesClouds()[current_vertex] = cnew;

      //logging merge
      char filename[100];
      sprintf(filename, "cloud_merge_after_%d_%d_%d.dat", _sgraph->currentVertex()->id(), reference_vertex->id(), current_vertex->id());
      ofstream os(filename);
      cnew->save(os);

      vertices_transforms_merged.insert(std::make_pair(reference_vertex, Eigen::Isometry2f::Identity())); //we insert ref_vertex because will be removed
      std::set<OptimizableGraph::Vertex*> vertices_for_new_edges;
      for (std::map<OptimizableGraph::Vertex*, Eigen::Isometry2f>::iterator itv = vertices_transforms_merged.begin(); itv!= vertices_transforms_merged.end(); itv++){
	OptimizableGraph::Vertex* mergedv = itv->first;
	std::cerr << "Vertex_merged:" << mergedv->id() << std::endl;
	//check edges which are entering or leaving v;
	OptimizableGraph::EdgeSet tmp(mergedv->edges());
	for (OptimizableGraph::EdgeSet::iterator ite=tmp.begin(); ite!=tmp.end(); ++ite){
	  OptimizableGraph::Edge* ev = (OptimizableGraph::Edge*)*ite;
	  OptimizableGraph::Vertex* fromv = (OptimizableGraph::Vertex*) ev->vertices()[0];
	  OptimizableGraph::Vertex* tov = (OptimizableGraph::Vertex*) ev->vertices()[1];

	  std::cerr << "Edge from: " << fromv->id() << " to: " << tov->id();
	  if (vertices_transforms_merged.find(fromv)!=vertices_transforms_merged.end() &&
	      vertices_transforms_merged.find(tov)!=vertices_transforms_merged.end()){
	    //both vertices have been merged -> remove edge
	    std::cerr << "... Removing";
	    _sgraph->graph()->removeEdge(ev);
	  }else if (vertices_transforms_merged.find(fromv)!=vertices_transforms_merged.end() && 
		    fromv!=current_vertex){
	    //the 'from' vertex has been merged, we will create a new edge connecting the current_vertex to its 'to', unless the from is already the current_vertex
	    std::cerr << "... Removing";
	    vertices_for_new_edges.insert(tov);
	    _sgraph->graph()->removeEdge(ev);
	  }else if (vertices_transforms_merged.find(tov)!=vertices_transforms_merged.end() && 
		    tov!=current_vertex){
	    //the 'to' vertex has been merged, we will create a new edge connecting the current_vertex to its 'from', unless the to is already the current_vertex
	    std::cerr << "... Removing";
	    vertices_for_new_edges.insert(fromv);
	    _sgraph->graph()->removeEdge(ev);
	  }
	  std::cerr << std::endl;
	}
      }

      for (std::set<OptimizableGraph::Vertex*>::iterator itv = vertices_for_new_edges.begin(); itv!= vertices_for_new_edges.end(); itv++){
	std::cerr << "Vertices for new edges: " << (*itv)->id()  << std::endl;
      }

      //adding edges with neighbors
      connectNeighbors(current_vertex, vertices_for_new_edges);

      //removing vertices from vsetToMerge (except the one remaining: current_vertex)
      OptimizableGraph::VertexSet::iterator itrm = vertices.find(current_vertex);
      vertices.erase(itrm);
      removeVerticesFromVset(vertices);
      //removing merged vertices from graph except the reference vertex
      std::cerr << "Removing merged vertices from graph." << std::endl;
      for (std::map<OptimizableGraph::Vertex*, Eigen::Isometry2f>::iterator itv = vertices_transforms_merged.begin(); itv!= vertices_transforms_merged.end(); itv++){
	VertexSE2* vertex_to_remove = (VertexSE2*)itv->first;
	if (vertex_to_remove != current_vertex){
	  std::cerr << "Removing from graph vertex: " << vertex_to_remove->id()  << std::endl;
	  //in case we remove a fixed vertex the current is the new fixed one
	  current_vertex->setFixed(vertex_to_remove->fixed()); 
	  //finally we remove vertex from graph
	  _sgraph->removeVertex(vertex_to_remove);
	}else
	  _sgraph->addScanFromCloud(current_vertex);
      }
    }else{
      //removing vertices from vsetToMerge
      removeVerticesFromVset(vertices); 
    }
    std::cerr << "Finished merge" << std::endl;
  }


  void GraphMerger::addVertexToMerge(VertexSE2* currentv){
    OptimizableGraph::VertexSet vertices_in_distance;
    VerticesFinder vf(_sgraph->graph());
    vf.findVerticesEuclideanDistance(vertices_in_distance, currentv, _vertex_merging_distance);

    addVerticesToMerge(vertices_in_distance);
  }

  void GraphMerger::addVerticesToMerge(OptimizableGraph::VertexSet& vertices){
    if (vertices.size() > 1){
      //add vertices to the set of vertices to merge.
      _vsetToMerge.push_back(vertices);
      _ableToMerge.push_back(true);
    }
  }

  bool GraphMerger::checkFreeVertices(OptimizableGraph::VertexSet vertices){
    //Checks whether these vertices are in the list for candidate closures.
    //If they are, we can not merge them yet, until the closures have been verified
    //std::cerr << "Checking if free" << std::endl;

    bool readyToMerge = true;  
    OptimizableGraph::EdgeSet closures_in_buffer = _sgraph->closureBuffer().edgeSet();
    for (OptimizableGraph::EdgeSet::iterator it=closures_in_buffer.begin(); it!=closures_in_buffer.end();it++){
      OptimizableGraph::Edge *e=(OptimizableGraph::Edge*)(*it);
      //std::cerr << "Edge in buffer: " << e->vertices()[0]->id() << " " << e->vertices()[1]->id() << std::endl;
      for (size_t i=0; i<e->vertices().size(); i++){
	OptimizableGraph::Vertex* v=(OptimizableGraph::Vertex*)e->vertices()[i];
	if (vertices.find(v)!=vertices.end()){
	  readyToMerge = false;
	  break;
	}
      }
    }
    return readyToMerge;
  }

  void GraphMerger::triggerMerge(){
    std::cerr << "Vertices pending to merge:" << std::endl;
    for (size_t i = 0; i < _vsetToMerge.size(); i++){
      //std::cerr << "abletomerge:" << _ableToMerge[i]; 
      OptimizableGraph::VertexSet vertices = _vsetToMerge[i];
      for (OptimizableGraph::VertexSet::iterator it=vertices.begin(); it!=vertices.end(); it++){
	std::cerr << " Vertex: " << (*it)->id();
      }
      std::cerr << std::endl;
    }
    std::cerr << std::endl;

    for (size_t i = 0; i < _vsetToMerge.size(); i++){
      std::cerr << "TRIGGERING SET" << std::endl;
      OptimizableGraph::VertexSet vertices = _vsetToMerge[i];
      for (OptimizableGraph::VertexSet::iterator it=vertices.begin(); it!=vertices.end(); it++){
	std::cerr << " Vertex: " << (*it)->id();
      }
      std::cerr << std::endl;
      if (checkFreeVertices(vertices) && _ableToMerge[i]){
	mergeVertices(vertices);
      }
    }

    std::cerr << "Cleanning..." << std::endl;
    assert((_vsetToMerge.size() == _ableToMerge.size())&& "something has been wrongly managed" );

    //cleaning vectors
    size_t sizev = _vsetToMerge.size();
    std::vector<bool> temp = _ableToMerge;
    size_t currenti = 0;
    for (size_t i = 0; i < sizev; i++){
      currenti++;
      if (!temp[i]){
	--currenti;
	_vsetToMerge.erase(_vsetToMerge.begin()+currenti);
	_ableToMerge.erase(_ableToMerge.begin()+currenti);
      }
    }  

    std::cerr << "TRIGGERING SET finished" << std::endl;
  }

  void GraphMerger::removeVertexFromVset(OptimizableGraph::Vertex* v){
  std:cerr << "Removing vertex: " << v->id() << std::endl;
    for (size_t i = 0; i < _vsetToMerge.size(); i++){
      OptimizableGraph::VertexSet& vertices = _vsetToMerge[i];
      OptimizableGraph::VertexSet::iterator itv = vertices.find(v);
      if (itv!=vertices.end()) {
	//remove v from this vertexset
	vertices.erase(itv);
	if (vertices.size()<2){
	  //remove vertices from vsetToMerge (invalidate this set)
	  _ableToMerge[i] = false;
	}
      }
    
    }
  }

  void GraphMerger::removeVerticesFromVset(OptimizableGraph::VertexSet vertices){

    for (OptimizableGraph::VertexSet::iterator it=vertices.begin(); it!=vertices.end(); it++){
      OptimizableGraph::Vertex* v = (OptimizableGraph::Vertex*)(*it);
      removeVertexFromVset(v);    
    }
  }

  void GraphMerger::connectNeighbors(OptimizableGraph::Vertex* reference_vertex, std::set<OptimizableGraph::Vertex*> neighbors){
    //connects reference_vertex with all the vertices from neighbors
    VertexSE2* refvse2 = (VertexSE2*) reference_vertex;
    for (std::set<OptimizableGraph::Vertex*>::iterator itv = neighbors.begin(); itv!= neighbors.end(); itv++){
      VertexSE2* curvse2 = (VertexSE2*)*itv;
	
      //creating edge from refvse2 to curvse2 unless this edge already exists
      bool exists = false;
      OptimizableGraph::EdgeSet tmp(refvse2->edges());
      for (OptimizableGraph::EdgeSet::iterator ite=tmp.begin(); ite!=tmp.end(); ++ite){
	OptimizableGraph::Edge* ev = (OptimizableGraph::Edge*)*ite;
	VertexSE2* fromv = (VertexSE2*) ev->vertices()[0];
	VertexSE2* tov = (VertexSE2*) ev->vertices()[1];		  
	    
	if ((fromv == refvse2 && tov == *itv) ||
	    (fromv == *itv && tov == refvse2)){
	  exists = true;

	  std::cerr << "Edge from: " << fromv->id() << " to: " << tov->id() << " already exists" << std::endl;
	
	  SE2 initial_relative_transf = fromv->estimate().inverse() * tov->estimate();
	
	  _c2DAligner->setReference(_sgraph->vertexCloud(fromv));
	  _c2DAligner->setCurrent(_sgraph->vertexCloud(tov));
	  _c2DAligner->compute(initial_relative_transf.toIsometry().cast<float>());
	  bool success = _c2DAligner->validate();
	  //success = false; //always add edges from relative pose estimation (avoids ruining loop closures?)
	  if (success){
	    std::cerr << "Recomputing." << std::endl;
	    SE2 relative_transf(_c2DAligner->T().cast<double>());
	    Eigen::Matrix3d inf = _c2DAligner->alignInformationMatrix().cast<double>();
	    EdgeSE2 *evse2 = (EdgeSE2*) ev;
	    evse2->setMeasurement(relative_transf);
	    evse2->setInformation(inf);
	  
	  }

	  break;
	}
      }
      //TODO:if exists -> not add but change info?
      if (exists || refvse2->id() == curvse2->id()){
	continue;		
      }

      std::cerr << "Computing new edge from: " << refvse2->id() << " to: " << curvse2->id() << std::endl;
      SE2 initial_relative_transf = refvse2->estimate().inverse() * curvse2->estimate();
    
      _c2DAligner->setReference(_sgraph->vertexCloud(refvse2));
      _c2DAligner->setCurrent(_sgraph->vertexCloud(curvse2));
      _c2DAligner->compute(initial_relative_transf.toIsometry().cast<float>());
      bool success = _c2DAligner->validate();
      //success = false; //always add edges from relative pose estimation (avoids ruining loop closures?)
      if (success){
	std::cerr << "adding edge with neighbor from alignment." << std::endl;
	SE2 relative_transf(_c2DAligner->T().cast<double>());
	//Eigen::Matrix3d inf = 100*Eigen::Matrix3d::Identity();
	Eigen::Matrix3d inf = _c2DAligner->alignInformationMatrix().cast<double>();
	_sgraph->addEdge(refvse2, curvse2, relative_transf, inf);
      }else{
	std::cerr << "adding edge with neighbor from pose estimation." << std::endl;
	Eigen::Matrix3d inf = 1000*Eigen::Matrix3d::Identity();
	_sgraph->addEdge(refvse2, curvse2, initial_relative_transf, inf);
      }
    }

    // //connecting also neighbors with each other
    // for (std::set<OptimizableGraph::Vertex*>::iterator it1 = neighbors.begin(); it1!= neighbors.end(); it1++){
    //   VertexSE2* v1 = (VertexSE2*)*it1;
    //   for (std::set<OptimizableGraph::Vertex*>::iterator it2 = std::next(it1, 1); it2!= neighbors.end(); it2++){
    //     VertexSE2* v2 = (VertexSE2*)*it2;
    //     //creating edge from v1 to v2 unless this edge already exists
    //     bool exists = false;
    //     OptimizableGraph::EdgeSet tmp(v1->edges());
    //     for (OptimizableGraph::EdgeSet::iterator ite=tmp.begin(); ite!=tmp.end(); ++ite){
    // 	OptimizableGraph::Edge* ev = (OptimizableGraph::Edge*)*ite;
    // 	OptimizableGraph::Vertex* fromv = (OptimizableGraph::Vertex*) ev->vertices()[0];
    // 	OptimizableGraph::Vertex* tov = (OptimizableGraph::Vertex*) ev->vertices()[1];		  
	
    // 	if ((fromv == v1 && tov == v2) ||
    // 	    (fromv == v2 && tov == v1)){
    // 	  exists = true;
    // 	  break;
    // 	}
    //     }
    //     if (exists)
    // 	continue;

    //     std::cerr << "adding edge between neighbor " << v1->id() << "and neighbor " << v2->id() << " from pose estimation." << std::endl;
    //     SE2 relative_transf = v1->estimate().inverse() * v2->estimate();
    //     Eigen::Matrix3d inf = 1000*Eigen::Matrix3d::Identity();
    //     _sgraph->addEdge(v1, v2, relative_transf, inf);
    //   }

    // }

  }

}
