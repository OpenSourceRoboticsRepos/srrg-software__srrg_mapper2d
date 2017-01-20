#include "scan_matcher/cloud2d_viewer.h"
#include "qapplication.h"
#include <fstream>
#include <iostream>
#include <sstream>
#include "scan_matcher/cloud2d.h"

using namespace std;
using namespace thin_navigation;

Cloud2DWithPose* loadCloud(const char* filename) {
    ifstream __is (filename);
    if (! __is.good())
      return 0;
    Cloud2DWithPose * c=new Cloud2DWithPose;
    if (! c->load(__is)) {
      delete c;
      return 0;
    }
    return c;
}

int main(int argc, char** argv) {
  if (argc<2) {
    cerr << "usage " << argv[0] << "<name of graph dump file>" << endl;
    return 0;
  }

  std::string dumpFilename=argv[1];
  cerr << "opening filename [" << dumpFilename << "]" << endl;
  ifstream is(dumpFilename.c_str());

  std::vector<Cloud2DWithPose*> clouds;

  const size_t line_length = 1024;
  char* buf=new char[line_length];
  while(is.good()){
    is.getline(buf, line_length);
    if (! is.good())
      break;
    cerr << "parsing line [" << buf <<"]" << endl;
    istringstream ls(buf);

    int cloudid;
    ls >> cloudid;
    Eigen::Vector3f pose;
    ls >> pose.x() >> pose.y() >> pose.z();

    char cloud_filename[1024];
    sprintf(cloud_filename, "cloud-%05d.dat", cloudid);
    cerr << "loading cloud from [" << cloud_filename << "]" << endl;
    Cloud2DWithPose* c=loadCloud(cloud_filename);
    if (c) {
      cerr << "success" << endl;
      c->setPose(v2t(pose));
      Eigen::Vector3f color(0.6, 0, 0);
      c->setColor(color);
      clouds.push_back(c);
    }
  }

  QApplication app(argc,argv);
  Cloud2DViewer viewer;
  viewer.clouds=clouds;
  viewer.show();
  app.exec();
}
