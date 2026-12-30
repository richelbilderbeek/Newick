#include <QApplication>
#include "qtnewickdemodialog.h"

int main(int argc, char *argv[])
{
  QApplication a(argc, argv);
  ribi::QtTestNewickDialog w;
  w.show();
  return a.exec();
}
