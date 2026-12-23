#include <workspace.h>

void tessem_nnReadAscii(TessemNN& tessem_nn, const String& filename) {
  ARTS_TIME_REPORT
  tessem_read_ascii(filename, tessem_nn);
}
