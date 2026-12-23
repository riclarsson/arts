#include <workspace.h>

void telsem_atlasReadAscii(TelsemAtlas& telsem_atlas, const String& filename, const Index& month) {
  ARTS_TIME_REPORT
  telsem_read_ascii(filename, telsem_atlas, month);
}
