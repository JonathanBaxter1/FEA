/*
UINT8[80]    – Header                 - 80 bytes
UINT32       – Number of triangles    - 04 bytes
foreach triangle                      - 50 bytes
    REAL32[3] – Normal vector         - 12 bytes
    REAL32[3] – Vertex 1              - 12 bytes
    REAL32[3] – Vertex 2              - 12 bytes
    REAL32[3] – Vertex 3              - 12 bytes
    UINT16    – Attribute byte count  - 02 bytes
end
*/

#include <stdio.h>
#include <stdlib.h>
#include <errno.h>
#include <stdint.h>

#define FOPEN(file, name, type) fopen(name, type); if (file == NULL) error("fopen failed")
#define FSEEK(file, offset, whence) if (fseek(file, offset, whence) != 0) error("fseek failed")
#define FREAD(buffer, size, count, file) if (fread(buffer, size, count, file) != count) error("fread failed")

void error(const char *message)
{
	if (errno == 0) {
		fprintf(stderr, message);
	} else {
		perror(message);
	}
	exit(1);
}

int main(int argc, char **argv)
{
	if (argc != 2) error("Usage: viewStl file.stl");
	FILE *file = FOPEN(file, argv[1], "rb");
	FSEEK(file, 80, SEEK_SET); // Skip header
	uint32_t numTris;
	FREAD(&numTris, sizeof(numTris), 1, file);

	float vertex1[3];
	float vertex2[3];
	float vertex3[3];
	for (size_t tri = 0; tri < numTris; tri++) {
		FSEEK(file, 12, SEEK_CUR); // Skip normal vec
		FREAD(vertex1, sizeof(*vertex1), 3, file);
		FREAD(vertex2, sizeof(*vertex2), 3, file);
		FREAD(vertex3, sizeof(*vertex3), 3, file);
		FSEEK(file, 2, SEEK_CUR); // Skip attribute
		printf("%f, %f, %f\n", vertex1[0], vertex1[1], vertex1[2]);
		printf("%f, %f, %f\n", vertex2[0], vertex2[1], vertex2[2]);
		printf("%f, %f, %f\n", vertex3[0], vertex3[1], vertex3[2]);
		printf("\n");
	}
	return 0;
}
